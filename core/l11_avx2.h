/*
 * l11_avx2.h: the integer fills of L__align11() and L__align11_noalign() for x86-64 with AVX2
 * and without AVX-512.  Included only by Lalign11.c, after lfill_prepare().
 *
 *   Lfill_kb()    the fill of the whole matrix in a striped layout, 8 columns per vector
 *   Lscore_kb()   the same recurrence when only the score is wanted
 *
 * Both compute the int32 recurrence that lfill_prepare() has shown to be equal to the
 * double-precision recurrence of L__align11(); see the comments in Lalign11.c.
 */

/* m ? b : a per lane, for a mask m of all-ones or all-zeros lanes.  (and/xor instead of
   vpblendvb, which is slower on some processors.) */
static inline __m256i l11_select( __m256i a, __m256i b, __m256i m )
{
	return( _mm256_xor_si256( a, _mm256_and_si256( _mm256_xor_si256( a, b ), m ) ) );
}

/* the largest of the 8 lanes */
static inline int l11_hmax( __m256i v )
{
	__m128i h = _mm_max_epi32( _mm256_castsi256_si128( v ), _mm256_extracti128_si256( v, 1 ) );
	h = _mm_max_epi32( h, _mm_shuffle_epi32( h, 0x4e ) );
	h = _mm_max_epi32( h, _mm_shuffle_epi32( h, 0xb1 ) );
	return( _mm_cvtsi128_si32( h ) );
}

/* a with lane 0 replaced by x */
static inline __m256i kb_first( __m256i a, int x )
{
	return( _mm256_blend_epi32( a, _mm256_set1_epi32( x ), 1 ) );
}

/* v moved up by 1, 2 or 4 lanes; the lanes left free are taken from fill */
static inline __m256i kb_shift1( __m256i v, __m256i fill )
{
	return( _mm256_blend_epi32( _mm256_permutevar8x32_epi32( v, _mm256_setr_epi32( 0, 0, 1, 2, 3, 4, 5, 6 ) ),
	                            fill, 1 ) );
}
static inline __m256i kb_shift2( __m256i v, __m256i fill )
{
	return( _mm256_blend_epi32( _mm256_permutevar8x32_epi32( v, _mm256_setr_epi32( 0, 0, 0, 1, 2, 3, 4, 5 ) ),
	                            fill, 3 ) );
}
static inline __m256i kb_shift4( __m256i v, __m256i fill )
{
	return( _mm256_permute2x128_si256( fill, v, 0x20 ) );
}

/*
 * Lfill_kb for AVX2: the striped fill described at the AVX-512 Lfill_kb in Lalign11.c, with 8
 * lanes instead of 16 (column c = j-1 lives in lane c / S, position c % S, S = ceil( lgth2 / 8 )).
 * Two things are stored differently:
 *
 * - The kind of a cell (0 diagonal, KB_H, KB_V, KB_STOP) is kept in the two low bits of the
 *   cell's stored value, value * 4 + kind, instead of in a separate byte.  lfill_prepare() keeps
 *   every value below 5e8 in magnitude, so value * 4 fits in an int, and an arithmetic shift
 *   right by 2 gives the value back, negative ones included.
 *
 * - Once the maximum so far is above the threshold, the column of a new maximum is not searched
 *   for in every row that raises it, but once at the end, in the last row that raised it (see
 *   the end of the function).
 *
 * The comparisons are the strict ones of the original loop, in the same order, so that a tie
 * is resolved in the same way: diagonal before horizontal gap before vertical gap.
 */
#define KB_H 1
#define KB_V 2
#define KB_STOP 3
static TLS int *kb_rows = NULL;
static TLS size_t kb_rcap = 0;
static TLS int kb_S, kb_ext, kb_v0;
#define KB_RSTRIDE ( (size_t)( kb_S + 1 ) * 8 )
/* row r's value at column c (striped vector c % S, lane c / S; vector 0 holds the shifted values) */
#define KB_RV( r, c ) ( kb_rows[(size_t)( r ) * KB_RSTRIDE + (size_t)( ( c ) % kb_S ) * 8 + ( c ) / kb_S] >> 2 )
#define KB_KIND( i, c ) ( kb_rows[(size_t)( i ) * KB_RSTRIDE + (size_t)( ( c ) % kb_S + 1 ) * 8 + ( c ) / kb_S] & 3 )

typedef struct
{
	int S, lgth2, ithr, pen, needwm;
	int *prev, *cur, *vm, *wmrow, *profrow;
	__m256i lanebase, carry, ltn, vmax;
} kb_row_state;

/*
 * One row of Lfill_kb.  Always inlined, and called once with the variable ext and once with
 * the constant 0: for ext == 0 (no gap extension penalty) the compiler then drops the
 * per-column offsets k*ext and their updates.  The operations are the same in both copies.
 */
static inline __attribute__((always_inline)) void kb_fill_row( kb_row_state *r, int ext )
{
	int s, S = r->S;
	const __m256i ninf = _mm256_set1_epi32( INT_MIN ), one = _mm256_set1_epi32( 1 );
	const __m256i vpen = _mm256_set1_epi32( r->pen ), vext = _mm256_set1_epi32( ext );
	const __m256i vthr = _mm256_set1_epi32( r->ithr ), vn = _mm256_set1_epi32( r->lgth2 );
	__m256i cext = _mm256_mullo_epi32( r->lanebase, vext ), e = ninf, carry = r->carry;
	__m256i cextpen = _mm256_add_epi32( cext, vpen ), vmax = ninf, pos = r->lanebase, ltn = ninf;

	for( s=0; s<S; s++ )
	{
		__m256i a = _mm256_srai_epi32( _mm256_load_si256( (const __m256i *)( r->prev + s*8 ) ), 2 );
		__m256i vmj = _mm256_load_si256( (const __m256i *)( r->vm + s*8 ) );
		__m256i t = _mm256_sub_epi32( a, cext ), m = _mm256_max_epi32( e, carry );
		__m256i g, wm, v, ch, cvt, clamp, ij;
		e = _mm256_max_epi32( e, t );
		g = _mm256_add_epi32( m, cextpen );    /* H + pen */
		ch = _mm256_cmpgt_epi32( g, a );
		wm = _mm256_max_epi32( a, g );
		g = _mm256_add_epi32( vmj, vpen );
		cvt = _mm256_cmpgt_epi32( g, wm );
		wm = _mm256_max_epi32( wm, g );
		_mm256_store_si256( (__m256i *)( r->vm + s*8 ), _mm256_add_epi32( _mm256_max_epi32( a, vmj ), vext ) );
		if( r->needwm ) _mm256_store_si256( (__m256i *)( r->wmrow + s*8 ), wm );
		vmax = _mm256_max_epi32( vmax, l11_select( ninf, wm, _mm256_cmpgt_epi32( vn, pos ) ) ); /* real columns only */
		clamp = _mm256_cmpgt_epi32( vthr, wm );
		ij = _mm256_and_si256( ch, _mm256_set1_epi32( KB_H ) );
		ij = l11_select( ij, _mm256_set1_epi32( KB_V ), cvt );
		ij = l11_select( ij, _mm256_set1_epi32( KB_STOP ), clamp );
		wm = _mm256_max_epi32( wm, vthr );
		v = _mm256_add_epi32( wm, _mm256_load_si256( (const __m256i *)( r->profrow + s*8 ) ) );
		_mm256_store_si256( (__m256i *)( r->cur + (size_t)( s+1 ) * 8 ),
		                    _mm256_or_si256( _mm256_slli_epi32( v, 2 ), ij ) );
		cext = _mm256_add_epi32( cext, vext );
		cextpen = _mm256_add_epi32( cextpen, vext );
		/* next row's T at column c+1, same lane except the last position (lane above, added
		   with vector 0 at the next row's start) */
		if( s < S-1 ) ltn = _mm256_max_epi32( ltn, _mm256_sub_epi32( v, cext ) );
		pos = _mm256_add_epi32( pos, one );
	}
	r->ltn = ltn;
	r->vmax = vmax;
}

static int Lfill_kb( double **amino_dynamicmtx, double **n_dynamicmtx, double scoreoffset,
                     char *s1, char *s2, int lgth1, int lgth2,
                     double *maxwmpt, int *endalipt, int *endaljpt )
{
	int i, c, k, l, s, S;
	int pen = penalty, ext = penalty_ex;
	int ithr, *prof[0x100], *profbuf, nprof = 0, *vm, *wmrow;
	int maxwm = INT_MIN, endali = 0, endalj = 0, endpend = 0;
	unsigned char *u1 = (unsigned char *)s1, *u2 = (unsigned char *)s2;
	unsigned char used[0x100];
	size_t rs, need;
	__m256i lanebase, ltn;
	const __m256i ninf = _mm256_set1_epi32( INT_MIN ), one = _mm256_set1_epi32( 1 );
	const __m256i vext = _mm256_set1_epi32( ext ), vn = _mm256_set1_epi32( lgth2 );

	if( !lfill_prepare( amino_dynamicmtx, n_dynamicmtx, scoreoffset, u1, u2, lgth1, lgth2, &ithr, used ) ) return( 0 );

	S = kb_S = ( lgth2 + 7 ) / 8;
	rs = KB_RSTRIDE;
	need = (size_t)( lgth1 + 1 ) * rs;
	if( need > ( (size_t)1 << 26 ) ) return( 0 ); /* more than 256 MB of rows: left to the other fills */
	if( need > kb_rcap )
	{
		aligned_free_64( kb_rows );
		kb_rows = aligned_alloc_64( sizeof( int ) * need );
		kb_rcap = need;
	}

	/* striped profiles: cell j = c+1 adds prof[.][j] (prof[.][lgth2] = 0; padding 0) */
	for( c=0; c<0x100; c++ )
	{
		prof[c] = NULL;
		if( used[c] ) nprof++;
	}
	profbuf = aligned_alloc_64( sizeof( int ) * nprof * S * 8 );
	k = 0;
	for( c=0; c<0x100; c++ ) if( used[c] )
	{
		prof[c] = profbuf + (size_t)k * S * 8;
		for( s=0; s<S; s++ ) for( l=0; l<8; l++ )
		{
			int j = l * S + s + 1;
			prof[c][s*8+l] = ( j < lgth2 ) ? (int)amino_dynamicmtx[c][u2[j]] : 0;
		}
		k++;
	}
	vm = aligned_alloc_64( sizeof( int ) * S * 8 * 2 );
	wmrow = vm + S * 8;

	/* row 0: R_0[c] = mtx[s1[0]][s2[c]] for c < lgth2 (0 in the padding); vm[j] = R_0[j-1] */
	for( s=0; s<S; s++ ) for( l=0; l<8; l++ )
	{
		int cc = l * S + s;
		kb_rows[s*8+l] = ( cc < lgth2 ) ? 4 * (int)amino_dynamicmtx[u1[0]][u2[cc]] : 0;
	}
	for( s=0; s<S; s++ )
		_mm256_store_si256( (__m256i *)( vm + s*8 ),
		                    _mm256_srai_epi32( _mm256_load_si256( (const __m256i *)( kb_rows + s*8 ) ), 2 ) );
	kb_v0 = kb_rows[0] >> 2; /* m[1] before row 1 overwrites R_0[0] */
	kb_ext = ext;

	{
		int lanes[8] __attribute__((aligned(32)));
		for( l=0; l<8; l++ ) lanes[l] = l * S;
		lanebase = _mm256_load_si256( (const __m256i *)lanes );
	}
	/* lane maxima of row 0's T (padding included: it only reaches padding) */
	{
		__m256i cext = _mm256_mullo_epi32( lanebase, vext );
		ltn = ninf;
		for( s=0; s<S; s++ )
		{
			if( s > 0 )
				ltn = _mm256_max_epi32( ltn, _mm256_sub_epi32(
					_mm256_srai_epi32( _mm256_load_si256( (const __m256i *)( kb_rows + s*8 ) ), 2 ), cext ) );
			cext = _mm256_add_epi32( cext, vext );
		}
	}

	for( i=1; i<=lgth1; i++ )
	{
		/* wmrow is needed to find the column of a new maximum; see the end of the function */
		int needwm = maxwm <= ithr;
		int *prev = kb_rows + (size_t)( i-1 ) * rs, *cur = kb_rows + (size_t)i * rs;
		int *profrow = ( i < lgth1 ) ? prof[u1[i]] : prof[u1[0]]; /* last row: cur[] is never read again */
		int special = (int)amino_dynamicmtx[u2[0]][u1[i-1]], rowmax; /* prev[0] = initverticalw[i-1] */
		__m256i r0, cext, lt, carry, vmax, pos;
		kb_row_state state;

		/* vector 0 of the previous row: its columns l*S, i.e. the previous lane's last cell, and
		   prev[0] in lane 0 */
		if( i == 1 ) r0 = kb_first( _mm256_load_si256( (const __m256i *)prev ), special * 4 );
		else r0 = kb_shift1( _mm256_load_si256( (const __m256i *)( prev + (size_t)S * 8 ) ),
		                     _mm256_set1_epi32( special * 4 ) );
		_mm256_store_si256( (__m256i *)prev, r0 );
		r0 = _mm256_srai_epi32( r0, 2 );
		/* lane maxima of T over the previous row, then the carry: the maximum over the lanes below,
		   and T_0 for lane 0 */
		cext = _mm256_mullo_epi32( lanebase, vext );
		lt = _mm256_max_epi32( ltn, _mm256_sub_epi32( r0, cext ) );
		carry = kb_shift1( lt, ninf );
		carry = _mm256_max_epi32( carry, kb_shift1( carry, ninf ) );
		carry = _mm256_max_epi32( carry, kb_shift2( carry, ninf ) );
		carry = _mm256_max_epi32( carry, kb_shift4( carry, ninf ) );
		carry = kb_first( carry, special ); /* T_0 = prev[0] */

		state.S = S;
		state.lgth2 = lgth2;
		state.ithr = ithr;
		state.pen = pen;
		state.needwm = needwm;
		state.prev = prev;
		state.cur = cur;
		state.vm = vm;
		state.wmrow = wmrow;
		state.profrow = profrow;
		state.lanebase = lanebase;
		state.carry = carry;
		if( ext == 0 ) kb_fill_row( &state, 0 );
		else kb_fill_row( &state, ext );
		ltn = state.ltn;
		vmax = state.vmax;

		rowmax = l11_hmax( vmax );
		if( rowmax > maxwm )
		{
			unsigned any = 0;
			int ln;
			maxwm = rowmax;
			endali = i;
			if( !needwm )
			{
				endpend = 1;
				continue;
			}
			endpend = 0;
			/* the first column holding it: the lowest lane that has it (lanes are in column order),
			   then its first position there */
			pos = lanebase;
			for( s=0; s<S; s++ )
			{
				__m256i eq = _mm256_cmpeq_epi32( _mm256_load_si256( (const __m256i *)( wmrow + s*8 ) ),
				                                 _mm256_set1_epi32( rowmax ) );
				any |= (unsigned)_mm256_movemask_ps(
					_mm256_castsi256_ps( _mm256_and_si256( _mm256_cmpgt_epi32( vn, pos ), eq ) ) );
				pos = _mm256_add_epi32( pos, one );
			}
			ln = __builtin_ctz( any );
			for( s=0; wmrow[s*8+ln] != rowmax; s++ )
				;
			endalj = ln * S + s + 1;
		}
	}

	if( endpend )
	{
		/* The column of the maximum, for a maximum above the threshold.  A cell that was clamped
		   to the threshold cannot hold it, and for every other cell wm is the stored value minus
		   the profile score that was added to it.  So the first column holding maxwm is found in
		   the stored row endali alone, in the same order as above: the lowest lane, then the
		   first position.  The values are read from where the row stored them (vectors 1 .. S):
		   vector 0 of a row is completed only when the next row starts. */
		int *r = kb_rows + (size_t)endali * rs;
		int *pr = ( endali < lgth1 ) ? prof[u1[endali]] : prof[u1[0]], ln;
		unsigned any = 0;
		__m256i pos = lanebase;
		for( s=0; s<S; s++ )
		{
			__m256i wm = _mm256_sub_epi32(
				_mm256_srai_epi32( _mm256_load_si256( (const __m256i *)( r + (size_t)( s+1 ) * 8 ) ), 2 ),
				_mm256_load_si256( (const __m256i *)( pr + s*8 ) ) );
			__m256i eq = _mm256_cmpeq_epi32( wm, _mm256_set1_epi32( maxwm ) );
			any |= (unsigned)_mm256_movemask_ps(
				_mm256_castsi256_ps( _mm256_and_si256( _mm256_cmpgt_epi32( vn, pos ), eq ) ) );
			pos = _mm256_add_epi32( pos, one );
		}
		ln = __builtin_ctz( any );
		for( s=0; ( r[( s+1 )*8+ln] >> 2 ) - pr[s*8+ln] != maxwm; s++ )
			;
		endalj = ln * S + s + 1;
	}

	aligned_free_64( profbuf );
	aligned_free_64( vm );
	*maxwmpt = (double)maxwm;
	*endalipt = endali;
	*endaljpt = endalj;
	return( 1 );
}

/*
 * Lscore_kb: the maximum that Lfill_kb finds, for L__align11_noalign(), which wants neither a
 * traceback nor the end point.  The recurrence and the layout are those of Lfill_kb, but only
 * one row is kept, no kind is stored, and the maximum is accumulated in a vector over all rows.
 *
 * row[s] lane l holds the value of column l*S+s+1 of the row filled last.  The next row reads
 * the columns one to the left: its first vector is row[S-1] moved up one lane, with the
 * column-0 value (mtx[s2[0]][s1[i-1]]) in lane 0, and its vector s+1 is the old row[s], which
 * is loaded before row[s] is overwritten.  ltn holds the lane maxima of value - column*ext over
 * all columns of a lane but its first, and the first vector completes them, as in Lfill_kb.
 * Padding columns are masked out of the maximum and can only influence higher columns.
 *
 * Returns 0 when the preconditions of lfill_prepare() do not hold.
 */
static TLS int *kb_score_mem = NULL;
static TLS size_t kb_score_cap = 0;
static int Lscore_kb( double **amino_dynamicmtx, double **n_dynamicmtx, double scoreoffset,
                      char *s1, char *s2, int lgth1, int lgth2, double *maxwmpt )
{
	int i, c, k, l, s, S;
	int pen = penalty, ext = penalty_ex;
	int ithr, *prof[0x100], nprof = 0, *row, *vm;
	unsigned char *u1 = (unsigned char *)s1, *u2 = (unsigned char *)s2;
	unsigned char used[0x100];
	size_t ns, need;
	__m256i lanebase, ltn, vmax;
	const __m256i ninf = _mm256_set1_epi32( INT_MIN ), one = _mm256_set1_epi32( 1 );
	const __m256i vpen = _mm256_set1_epi32( pen ), vext = _mm256_set1_epi32( ext ), vn = _mm256_set1_epi32( lgth2 );

	if( !lfill_prepare( amino_dynamicmtx, n_dynamicmtx, scoreoffset, u1, u2, lgth1, lgth2, &ithr, used ) ) return( 0 );

	/* Two identical strings.  If every letter that occurs has the same score M >= 0 against
	   itself, no pair of letters scores more than M, the gap costs are not positive and the
	   threshold is at most M, then no local alignment scores more than M per pair of residues,
	   that is more than lgth1 * M, and the alignment of the string with itself, without gaps,
	   scores exactly that.  (The caller does not use this function's result when it is 0.) */
	if( lgth1 == lgth2 && pen <= 0 && ext <= 0 && !memcmp( u1, u2, lgth1 ) )
	{
		int self = (int)amino_dynamicmtx[u1[0]][u1[0]], valid = self >= 0 && ithr <= self;
		for( c=0; c<0x100 && valid; c++ ) if( used[c] )
		{
			if( amino_dynamicmtx[c][c] != self )
			{
				valid = 0;
				break;
			}
			for( k=0; k<0x100; k++ ) if( used[k] && amino_dynamicmtx[c][k] > self )
			{
				valid = 0;
				break;
			}
		}
		if( valid )
		{
			*maxwmpt = (double)( (int64_t)self * lgth1 );
			return( 1 );
		}
	}

	S = ( lgth2 + 7 ) / 8;
	ns = (size_t)S * 8;
	for( c=0; c<0x100; c++ )
	{
		prof[c] = NULL;
		if( used[c] ) nprof++;
	}
	/* one buffer, kept between calls: the row, the vertical states, then the profiles */
	need = (size_t)( nprof + 2 ) * ns;
	if( need > kb_score_cap )
	{
		aligned_free_64( kb_score_mem );
		kb_score_mem = aligned_alloc_64( sizeof( int ) * need );
		kb_score_cap = need;
	}
	row = kb_score_mem;
	vm = row + ns;
	k = 0;
	for( c=0; c<0x100; c++ ) if( used[c] )
	{
		prof[c] = vm + (size_t)( k+1 ) * ns;
		for( s=0; s<S; s++ ) for( l=0; l<8; l++ )
		{
			int j = l * S + s + 1;
			prof[c][s*8+l] = ( j < lgth2 ) ? (int)amino_dynamicmtx[c][u2[j]] : 0;
		}
		k++;
	}
	for( s=0; s<S; s++ ) for( l=0; l<8; l++ )
	{
		int cc = l * S + s;
		row[s*8+l] = prof[u1[0]][s*8+l];
		vm[s*8+l] = ( cc < lgth2 ) ? (int)amino_dynamicmtx[u1[0]][u2[cc]] : 0;
	}
	{
		int lanes[8] __attribute__((aligned(32)));
		for( l=0; l<8; l++ ) lanes[l] = l * S;
		lanebase = _mm256_load_si256( (const __m256i *)lanes );
	}
	{
		__m256i cext = _mm256_add_epi32( _mm256_mullo_epi32( lanebase, vext ), vext );
		ltn = ninf;
		for( s=0; s<S-1; s++ )
		{
			ltn = _mm256_max_epi32( ltn,
			                        _mm256_sub_epi32( _mm256_load_si256( (const __m256i *)( row + s*8 ) ), cext ) );
			cext = _mm256_add_epi32( cext, vext );
		}
	}

	vmax = ninf;
	for( i=1; i<=lgth1; i++ )
	{
		int *profrow = ( i < lgth1 ) ? prof[u1[i]] : prof[u1[0]];
		int special = (int)amino_dynamicmtx[u2[0]][u1[i-1]];
		__m256i a = kb_shift1( _mm256_load_si256( (const __m256i *)( row + (size_t)( S-1 ) * 8 ) ),
		                       _mm256_set1_epi32( special ) );
		__m256i cext = _mm256_mullo_epi32( lanebase, vext ), e = ninf, lt, carry, cextpen, pos = lanebase;
		const __m256i vthr = _mm256_set1_epi32( ithr );

		lt = _mm256_max_epi32( ltn, _mm256_sub_epi32( a, cext ) );
		carry = kb_shift1( lt, ninf );
		carry = _mm256_max_epi32( carry, kb_shift1( carry, ninf ) );
		carry = _mm256_max_epi32( carry, kb_shift2( carry, ninf ) );
		carry = _mm256_max_epi32( carry, kb_shift4( carry, ninf ) );
		carry = kb_first( carry, special );
		cextpen = _mm256_add_epi32( cext, vpen );
		ltn = ninf;
		for( s=0; s<S; s++ )
		{
			__m256i nexta = _mm256_load_si256( (const __m256i *)( row + s*8 ) );
			__m256i vmj = _mm256_load_si256( (const __m256i *)( vm + s*8 ) );
			__m256i t = _mm256_sub_epi32( a, cext ), m = _mm256_max_epi32( e, carry ), wm, v;
			e = _mm256_max_epi32( e, t );
			wm = _mm256_max_epi32( a, _mm256_add_epi32( m, cextpen ) );
			wm = _mm256_max_epi32( wm, _mm256_add_epi32( vmj, vpen ) );
			_mm256_store_si256( (__m256i *)( vm + s*8 ), _mm256_add_epi32( _mm256_max_epi32( a, vmj ), vext ) );
			vmax = _mm256_max_epi32( vmax, l11_select( ninf, wm, _mm256_cmpgt_epi32( vn, pos ) ) );
			v = _mm256_add_epi32( _mm256_max_epi32( wm, vthr ),
			                      _mm256_load_si256( (const __m256i *)( profrow + s*8 ) ) );
			_mm256_store_si256( (__m256i *)( row + s*8 ), v );
			cext = _mm256_add_epi32( cext, vext );
			cextpen = _mm256_add_epi32( cextpen, vext );
			if( s < S-1 ) ltn = _mm256_max_epi32( ltn, _mm256_sub_epi32( v, cext ) );
			pos = _mm256_add_epi32( pos, one );
			a = nexta;
		}
	}
	*maxwmpt = (double)l11_hmax( vmax );
	return( 1 );
}

/* Frees the buffers that Lfill_kb() and Lscore_kb() keep between calls (one set per thread). */
static void kb_release( void )
{
	aligned_free_64( kb_rows );
	kb_rows = NULL;
	kb_rcap = 0;
	aligned_free_64( kb_score_mem );
	kb_score_mem = NULL;
	kb_score_cap = 0;
}

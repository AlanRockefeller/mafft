/*
 * l11_avx2.h: the integer fills of L__align11() and L__align11_noalign() for x86-64 with AVX2
 * and without AVX-512.  Included only by Lalign11.c, after lfill_prepare().
 *
 *   Lfill_kb()    the fill of the whole matrix in a striped layout, 8 columns per vector
 *   Lscore_kb()   the same recurrence when only the score is wanted
 *   lband_try()   the same fill restricted to a band of diagonals, used when a lower bound on
 *                 the score proves that no cell outside the band can matter
 *
 * All three compute the int32 recurrence that lfill_prepare() has shown to be equal to the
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

/*
 * The banded fill
 *
 * lband_try() fills only a band of diagonals of the matrix and returns exactly what the fill of
 * the whole matrix returns: the same raw maximum, the same end cell and the same traceback.  It
 * does so only when the argument below proves that no cell outside the band can matter;
 * otherwise it declines and the caller fills the whole matrix.
 *
 * Notation.  m = lgth1, n = lgth2, N = min(m,n), D = m-n.  T is the threshold of
 * lfill_prepare(): a cell whose raw value is below T restarts from T.  The gap costs pen and ext
 * are <= 0.  M > 0 is an integer with M >= T and M >= every substitution score the fill can
 * read.
 *
 * Histories.  A history is what one value of the recurrence stands for: a start, then pairs of
 * residues, each after the previous one in both sequences, with a gap cost (<= 0) between two
 * pairs that are not adjacent.  The start is a pair in row 0 or column 0, worth its substitution
 * score, or a restart at a cell (i,j) with i,j >= 1, worth T plus the substitution score of
 * (i,j).  The value stored for a cell is the largest score of a history ending with that pair.
 * The raw value wm(i,j), whose maximum over the matrix is the result, is the largest score of a
 * history that has consumed i residues of seq1 and j of seq2 and may go on with the pair (i,j).
 * Both are states of the diagonal i-j.
 *
 * The bound.  A history that passes through a state in which x residues of seq1 and y of seq2
 * are consumed has at most min(x,y) pairs before it and min(m-x,n-y) after it, in total at most
 *     Q = min(x,y) + min(m-x,n-y) = N - dist( x-y, [min(0,D), max(0,D)] ),
 * where dist is the distance from the diagonal x-y to that interval of diagonals.  If the
 * history began with a restart at (i,j), count T as one more pair, placed at (i-1,j-1): that
 * place exists because i,j >= 1, it precedes every state of the history, and T <= M.  So a
 * history that passes through a state of a diagonal with budget Q scores at most M*Q, whatever
 * its start and however it continues.
 *
 * The certificate.  Let L > max(T,0) be the score of some history, so that the maximum of the
 * whole matrix is at least L, and let K = ceil(L/M) and r = N-K, with 1 <= K <= N.  The band is
 *     min(0,D) - r  <=  i-j  <=  max(0,D) + r.
 * A diagonal outside it has dist >= r+1, hence Q <= K-1, and every history that touches it
 * scores at most M*(K-1) < L.  The inequality is strict, also when M divides L.
 *
 * Why the band fill returns the same result.  The band fill is the same recurrence with every
 * state outside the band empty, so each of its values is the largest score among the histories
 * that end there and stay inside the band.  Hence
 *  (a) no value of the band fill is above the whole fill's value of the same state;
 *  (b) where the whole fill's value belongs to a history that goes on to end at L or above, the
 *      band fill has the same value, because that history stays inside the band.
 * The whole fill's maximum is at least L.  By (b) the band fill has it in every cell where the
 * whole fill has it, and by (a) in no other cell, and nothing larger: the maximum and its first
 * cell in row-major order are the same.  Going back from that cell, every cell of the path lies
 * on a history that ends at the maximum.  A candidate of such a cell (the diagonal, a horizontal
 * gap from some column, a vertical gap from some row) that equals the cell's raw value in the
 * whole fill extends to such a history too, so by (b) it has the same value in the band fill;
 * every other candidate is smaller in the whole fill and, by (a), in the band fill.  The
 * comparisons that choose between diagonal, horizontal and vertical (the diagonal wins a tie,
 * then the horizontal gap), the stop test and the search for the first gap origin therefore
 * come out the same in every cell of the path, and the traceback is identical.
 *
 * Where L comes from.  By (a) the raw maximum of any band fill is the score of a history.
 * lband_try() first runs a narrow score-only band where the alignment is likely to be, takes
 * its maximum as L and derives the band of the certificate from it.  Which first band is tried
 * and whether the certificate's band is narrow enough to be worth taking are decided by
 * estimated cost; those choices change the time, never the result.
 */
#define LBAND_NEG ( INT_MIN / 2 ) /* an empty state: below every filled value, never overflows */
/*
 * The reference for the self-check of lband_score(): the raw maximum over the cells with
 * lo <= i-j <= hi, computed row by row with the loop of Lfill_int.  Row i fills
 * j in [ja, jb] = [max(1,i-hi), min(lgth2,i-lo)] with Lfill_int's rules; a state built only
 * from cells outside the band is LBAND_NEG.  Every cell the window reads is in the band: the
 * diagonal prev[j-1] and the horizontal terms prev[k] (k >= ja-1, or column 0 when ja == 1)
 * lie in row i-1's window, and column j enters the window exactly when cell (i-1,j-1) does,
 * so its vertical state starts empty there (row 1 starts from row 0, as Lfill_int does).
 * Returns 0 when it cannot run (the preconditions of lfill_prepare(), or memory).
 */
static int lband_score_rowmajor( double **amino_dynamicmtx, double **n_dynamicmtx, double scoreoffset,
                                 char *s1, char *s2, int lgth1, int lgth2, int lo, int hi, long long *maxwmpt )
{
	int i, j, c, k, ja, jb, jbprev;
	int pen = penalty, ext = penalty_ex;
	int ithr, *prof[0x100], *profbuf, nprof = 0;
	int *rows, *prev, *cur, *vm;
	int tbest;
	int maxwm, rowmax;
	unsigned char *u1 = (unsigned char *)s1, *u2 = (unsigned char *)s2;
	unsigned char used[0x100];
	size_t stride, need;

	if( !lfill_prepare( amino_dynamicmtx, n_dynamicmtx, scoreoffset, u1, u2, lgth1, lgth2, &ithr, used ) )
		return( 0 );
	for( c=0; c<0x100; c++ ) prof[c] = NULL;
	for( c=0; c<0x100; c++ ) if( used[c] ) nprof++;
	profbuf = malloc( sizeof( int ) * nprof * ( lgth2 + 4 ) );
	if( profbuf == NULL ) return( 0 );
	k = 0;
	for( c=0; c<0x100; c++ ) if( used[c] )
	{
		double *row = amino_dynamicmtx[c];
		prof[c] = profbuf + k * ( lgth2 + 4 );
		for( j=0; j<lgth2; j++ ) prof[c][j] = (int)row[u2[j]];
		prof[c][lgth2] = 0;
		k++;
	}
	/* every row is kept, each with free slots in front (prev[-1] seeds the vector scan) */
	stride = ( ( lgth2 + 9 ) + 7 ) & ~7;
	need = (size_t)( lgth1 + 1 ) * stride + 16;
	if( need > ( (size_t)1 << 26 ) )
	{
		free( profbuf );
		return( 0 );
	}
	rows = malloc( sizeof( int ) * need );
	vm = malloc( sizeof( int ) * ( lgth2 + 16 ) );
	if( !rows || !vm )
	{
		free( profbuf );
		free( rows );
		free( vm );
		return( 0 );
	}

	cur = rows + 8;
	for( j=0; j<lgth2; j++ ) cur[j] = prof[u1[0]][j];
	cur[lgth2] = 0;
	jbprev = ( 1-lo < lgth2 ) ? 1-lo : lgth2;
	for( j=1; j<=jbprev; j++ ) vm[j] = cur[j-1];

	maxwm = INT_MIN;
	for( i=1; i<=lgth1; i++ )
	{
		int *profrow = ( i < lgth1 ) ? prof[u1[i]] : prof[u1[0]]; /* last row: as Lfill_int */
		prev = rows + 8 + (size_t)( i-1 ) * stride;
		cur = prev + stride;
		prev[0] = (int)amino_dynamicmtx[u2[0]][u1[i-1]];
		ja = ( i-hi > 1 ) ? i-hi : 1;
		jb = ( i-lo < lgth2 ) ? i-lo : lgth2;
		for( j=jbprev+1; j<=jb; j++ ) vm[j] = LBAND_NEG; /* columns entering the band */
		if( jb > jbprev ) jbprev = jb;
		if( i < lgth1 ) cur[0] = (int)amino_dynamicmtx[u2[0]][u1[i]];
		if( ja > jb ) continue;
		if( ja == 1 )
		{
			prev[-1] = prev[0] - ext;
			tbest = prev[0];
		}
		else /* column ja-2 of row i-1 is outside the band */
		{
			prev[ja-2] = LBAND_NEG;
			tbest = LBAND_NEG;
		}
		rowmax = INT_MIN;
		j = ja;
		{
			const __m256i vpen = _mm256_set1_epi32( pen ), vext = _mm256_set1_epi32( ext );
			const __m256i vthr = _mm256_set1_epi32( ithr );
			const __m256i ninf = _mm256_set1_epi32( INT_MIN );
			const __m256i fill1 = _mm256_setr_epi32( INT_MIN, 0, 0, 0, INT_MIN, 0, 0, 0 );
			const __m256i fill2 = _mm256_setr_epi32( INT_MIN, INT_MIN, 0, 0, INT_MIN, INT_MIN, 0, 0 );
			const __m256i idx3 = _mm256_set1_epi32( 3 ), last = _mm256_set1_epi32( 7 );
			const __m256i ext8 = _mm256_set1_epi32( 8 * ext );
			__m256i vmax = ninf, cv = ninf;
			/* lane l of the block at j stands for k = j-2+l */
			__m256i kext = _mm256_mullo_epi32( _mm256_add_epi32( _mm256_set1_epi32( ja-2 ),
			                                                     _mm256_setr_epi32( 0, 1, 2, 3, 4, 5, 6, 7 ) ), vext );
			__m256i kext1pen = _mm256_add_epi32( kext, _mm256_set1_epi32( ext + pen ) );
			for( ; j+7<=jb; j+=8 )
			{
				__m256i p = _mm256_loadu_si256( (__m256i *)( prev + j - 1 ) );
				__m256i v = _mm256_sub_epi32( _mm256_loadu_si256( (__m256i *)( prev + j - 2 ) ), kext );
				__m256i x, g, wm, vmj;
				x = _mm256_max_epi32( v, _mm256_or_si256( _mm256_bslli_epi128( v, 4 ), fill1 ) );
				x = _mm256_max_epi32( x, _mm256_or_si256( _mm256_bslli_epi128( x, 8 ), fill2 ) );
				x = _mm256_max_epi32( x, _mm256_blend_epi32( ninf, _mm256_permutevar8x32_epi32( x, idx3 ), 0xf0 ) );
				x = _mm256_max_epi32( x, cv );
				cv = _mm256_permutevar8x32_epi32( x, last );
				wm = p;
				g = _mm256_add_epi32( x, kext1pen );
				wm = _mm256_max_epi32( wm, g );
				vmj = _mm256_loadu_si256( (__m256i *)( vm + j ) );
				g = _mm256_add_epi32( vmj, vpen );
				wm = _mm256_max_epi32( wm, g );
				_mm256_storeu_si256( (__m256i *)( vm + j ), _mm256_add_epi32( _mm256_max_epi32( p, vmj ), vext ) );
				vmax = _mm256_max_epi32( vmax, wm );
				wm = _mm256_max_epi32( wm, vthr );
				_mm256_storeu_si256( (__m256i *)( cur + j ),
				                     _mm256_add_epi32( wm, _mm256_loadu_si256( (__m256i *)( profrow + j ) ) ) );
				kext = _mm256_add_epi32( kext, ext8 );
				kext1pen = _mm256_add_epi32( kext1pen, ext8 );
			}
			if( j > ja )
			{
				rowmax = l11_hmax( vmax );
				tbest = _mm256_cvtsi256_si32( cv );
			}
		}
		for( ; j<=jb; j++ )
		{
			int p = prev[j-1], wm = p, g;
			if( j >= 2 )
			{
				int q = prev[j-2] - ( j-2 ) * ext;
				if( q > tbest ) tbest = q;
			}
			g = tbest + ( j-1 ) * ext + pen;
			if( g > wm ) wm = g;
			g = vm[j] + pen;
			if( g > wm ) wm = g;
			if( p > vm[j] ) vm[j] = p;
			vm[j] += ext;
			rowmax = ( wm > rowmax ) ? wm : rowmax;
			if( wm < ithr ) wm = ithr;
			cur[j] = wm + profrow[j];
		}
		if( rowmax > maxwm ) maxwm = rowmax;
	}
	free( profbuf );
	free( rows );
	free( vm );
	*maxwmpt = maxwm;
	return( 1 );
}

/*
 * The striped band fill: Lfill_band's recurrence over a band of diagonals, in diagonal coordinates.
 * With a geometry (ghi, W = 8*S), slot d = l*S + s (lane l, position s) of row i is the diagonal
 * i-j = ghi-d, i.e. column j = i-ghi+d.  The diagonal predecessor (i-1, j-1) is slot d of the
 * previous row; the horizontal term max_{k<=j-2} prev[k] + (j-1-k)*ext is
 * max_{d'<=d-1} P[d'] + (d-d')*ext over the previous row, a lane-local running maximum plus a
 * carry from the lower lanes, as in Lfill_kb (for j = 1, where Lfill_int also allows k = 0, that
 * candidate is the diagonal plus pen <= 0 and never wins); column j's vertical state moves from
 * slot d to d-1 at the next row.  Column 0 (the reversed-access mtx[s2[0]][s1[r]] that Lfill_int
 * puts in prev[0]) sits at slot ghi-r, and a slot with j < 1, j > lgth2 or outside the geometry
 * holds LBAND_NEG.  Substitution scores are a two-table lookup on seq2's letter codes (at most 15
 * letters; code ncode is the zero past the last column), striped per run of rows.
 *
 * store == 0: only the raw maximum (for L).  store == 1: every row is kept as Lfill_kb keeps it,
 * value*4 | kind (KB_H, KB_V, KB_STOP), and the first row-major cell of the maximum is found
 * as in Lfill_kb; lband_ijv()/lband_isstop() below then serve Ltracking.
 *
 * step == 0: one geometry, the diagonals lo..hi (a multiple of 8), for every row.
 * step > 0 (store only): the rows are filled in runs of step rows and the geometry is chosen per
 * run, which never loses a cell of the band:
 *  - clipping: rows i..ib have cells only on the diagonals i-lgth2 .. i-1 and the column-0 value
 *    of row i on diagonal i, so the run keeps max(blo, i-lgth2) .. min(bhi, ib) of the band
 *    [blo, bhi].  A slot that enters this way had no cell in any earlier row.
 *  - shrinking (Lcut > 0, see "Narrowing the band" below): [blo, bhi] itself is narrowed between runs
 *    to the diagonals that a history scoring at least Lcut can still use.
 * When the geometry changes, the two row states (P: the previous row's values, V: the vertical
 * states) are moved to their new slots, slots without a predecessor are LBAND_NEG, and the lane
 * maxima of the horizontal carry are rebuilt from P.
 */
#define LBAND_NEGENC INT_MIN                 /* no stored cell: decodes below every value */
/* The rows kept by the last lband_fill.  A segment is a run of rows stored with one geometry:
   row r of the segment starts at off + (r-first)*W, and slot d of it (diagonal hi-d) is the
   word ( d % S ) * 8 + d / S.  inv = ceil( 2^40 / S ) gives d / S without a division (S < 2^17). */
typedef struct
{
	int first, hi, S, W;
	unsigned long long inv;
	size_t off;
} lband_seg;
static TLS int *lband_rows = NULL;
static TLS size_t lband_cap = 0;
static TLS lband_seg *lband_segs = NULL;
static TLS int *lband_rowseg = NULL;
static TLS int lband_segcap = 0, lband_rowsegcap = 0, lband_lastrow = -1;
static TLS int lband_lomin, lband_ext, lband_v0;
/* the stored word of row r, column col, or LBAND_NEGENC where that row keeps no such slot */
static inline int lband_word( int r, int col )
{
	const lband_seg *g;
	int d, q;
	if( r < 0 || r > lband_lastrow ) return( LBAND_NEGENC );
	g = lband_segs + lband_rowseg[r];
	d = col - r + g->hi;
	if( d < 0 || d >= g->W ) return( LBAND_NEGENC );
	/* d / S.  The multiply is exact while 8*S*S < 2^40 (d < 8*S and inv - 2^40/S < 1); checked
	   exhaustively for every S below 2^17.  A wider segment (millions of diagonals) divides. */
	q = ( g->S < ( 1 << 17 ) ) ? (int)( ( (unsigned long long)d * g->inv ) >> 40 ) : d / g->S;
	return( lband_rows[g->off + (size_t)( r - g->first ) * g->W + (size_t)( d - q * g->S ) * 8 + q] );
}

/* Lfill_int's LROW( r )[col], or LBAND_NEG outside the band */
static inline int lband_rv( int r, int col )
{
	int x = lband_word( r, col );
	return( x == LBAND_NEGENC ? LBAND_NEG : x >> 2 );
}

static TLS int *lband_buf = NULL;
static TLS size_t lband_bufcap = 0;
/*
 * Narrowing the band between runs of rows (Lcut > 0).
 *
 * Notation.  T = ithr, M = mx >= every substitution score that can be read and >= max(T,0),
 * pen, ext <= 0, L = Lcut <= the full fill's maximum (it is the maximum of a band fill, whose
 * every value is the score of a real history).  A history is a run of the recurrence from its
 * last restart (or boundary start) on; its value at the pair (i,c) of residues is v(i,c) and it
 * ends at a cell whose raw value enters the maximum.  Call a set of histories dead when each of
 * them, however it is completed, ends below L.  A fill that leaves out candidates of dead
 * histories only, and otherwise follows the recurrence, has in every cell a value that is the
 * score of a real history and at most the full fill's; on every history ending at or above L --
 * the winner, anything tied with it, and every candidate that ties or beats the choice made in a
 * cell of such a history -- it has the full fill's values, because a candidate that reached the
 * full fill's value there only through a dead history would complete to a dead history at or
 * above L.  So the maximum, its first row-major cell, the kinds along the winning path and the
 * first gap origins (which the replay finds among values that are never above the full fill's)
 * are the full fill's.  This is the argument at the top of this section with "touches a diagonal
 * outside the band" replaced by "dead".
 *
 * What is dead after row i0 (rows 1..i0 filled, R1 = lgth1-1-i0 residues of seq1 left to pair).
 * Every history that continues past row i0 crosses it in exactly one of three ways:
 *  A. its last pair up to row i0 is (i0,c), value a = P[slot], on diagonal dg = i0-c, with
 *     R2 = lgth2-1-c residues of seq2 left (c = 0 is the column-0 start of row i0);
 *  G. a vertical gap is open across row i0 in column jv-1: V[slot] is the best such value, the
 *     gap costs pen when it lands on a pair (i,jv), i > i0; take a = V[slot] + pen, the
 *     diagonal of the earliest landing dg = i0+1-jv and R2 = lgth2-jv;
 *  F. it starts or restarts after row i0, at a pair (i,c) with i > i0, worth at most
 *     a0 = M + max(T,0).
 * A history crossing by A or G gains at most M per later pair, so it ends at or below
 * a + M*min(R1,R2); if that is below L the crossing is dead and may be dropped (its slot need not
 * be kept).  Otherwise it is alive, its diagonal dg is kept, and to reach a cell g diagonals
 * above dg it must leave at least g more residues of seq1 unpaired, in at least one gap, so it
 * ends at or below a [+ pen for A] + g*ext + M*min(R1-g, R2); the same with R2-g for g diagonals
 * below.  A candidate band [elo, ehi] is certified on its upper side when every crossing above
 * ehi is dead and every other one has its bound for g = ehi+1-dg below L, and likewise on its
 * lower side; lband_sweep() tests one candidate per side in one pass over the row (with
 * max(P,V) + pen for a, which covers both kinds; for G the second opening of a horizontal gap
 * is not charged: the bounds are only weaker), and the search below adopts only candidates that
 * passed.
 * A history of kind F starting at (i,c) ends at or below a0 + M*min(lgth1-1-i, lgth2-1-c).
 * With Kf the least k such that a0 + M*k >= L: if lgth1-2-i0 < Kf no such history reaches L.
 * Otherwise one that touches a diagonal below blo' has left i-c-blo'+1 or more residues of seq2
 * unpaired before or at that point, so it pairs at most lgth2-3-i0+blo' later residues, and one
 * that touches a diagonal above bhi' at most lgth1-2-bhi'; both are below Kf when
 * blo' <= Kf+2+i0-lgth2 and bhi' >= lgth1-1-Kf.
 * The new band is the smallest [blo', bhi'] inside the old one that meets all of this.  If
 * nothing is alive and no F history can reach L, no later cell reaches L and the fill stops.
 * Everything dropped is dead: the slots outside [blo', bhi'] of row i0 (dead crossings of kind A,
 * so they may also leave the horizontal carry), the vertical states outside it (dead crossings
 * of kind G, including a column that would come back into the band later), and every cell of a
 * later row outside it (reached only by dead crossings, by an alive crossing past its bound, or
 * by an F history past its bound).  The band never grows, so a diagonal once dropped stays so;
 * slots computed beyond [blo', bhi'] for padding hold scores of real histories and are harmless.
 */
/*
 * One pass over the crossings of row i0 for the candidate band [elo, ehi] (see "Narrowing the band").
 * Slot d of the geometry (ghi, S) is the diagonal dg = ghi-d with R2 = R2base-d residues of seq2
 * left; it is a crossing when 0 <= R2 <= lgth2-1 and it counts when blo <= dg <= bhi.
 * Returns bit 0: a crossing is alive; bit 1: elo is not certified; bit 2: ehi is not certified.
 * 32-bit lanes suffice: lfill_prepare() keeps |values|, mx*(lgth1+lgth2) and |ext|*(lgth1+lgth2)
 * below 2.5e8, and empty slots are raised to -2^29, below every real value.
 */
static inline int lband_sweep( const int *P, const int *V, int S, int ghi, int blo, int bhi, int R1, int R2base,
                               int lgth2, int pen, int ext, int mx, int L, int elo, int ehi )
{
	const __m256i fl = _mm256_set1_epi32( -( 1 << 29 ) ), vpen = _mm256_set1_epi32( pen );
	const __m256i vext = _mm256_set1_epi32( ext ), vmx = _mm256_set1_epi32( mx );
	const __m256i vL1 = _mm256_set1_epi32( L - 1 ), vR1 = _mm256_set1_epi32( R1 );
	const __m256i zero = _mm256_setzero_si256(), one = _mm256_set1_epi32( 1 );
	const __m256i vghi = _mm256_set1_epi32( ghi ), vblo1 = _mm256_set1_epi32( blo - 1 );
	const __m256i vbhi1 = _mm256_set1_epi32( bhi + 1 ), vR2b = _mm256_set1_epi32( R2base );
	const __m256i vehi1 = _mm256_set1_epi32( ehi + 1 ), velo1 = _mm256_set1_epi32( elo - 1 );
	const __m256i vm1 = _mm256_set1_epi32( -1 ), vl2 = _mm256_set1_epi32( lgth2 );
	__m256i d = _mm256_mullo_epi32( _mm256_setr_epi32( 0, 1, 2, 3, 4, 5, 6, 7 ), _mm256_set1_epi32( S ) );
	__m256i any = zero, badlo = zero, badhi = zero;
	int s;
	for( s=0; s<S; s++ )
	{
		__m256i p = _mm256_max_epi32( _mm256_load_si256( (const __m256i *)( P + s*8 ) ), fl );
		__m256i v = _mm256_max_epi32( _mm256_load_si256( (const __m256i *)( V + s*8 ) ), fl );
		__m256i dg = _mm256_sub_epi32( vghi, d ), R2 = _mm256_sub_epi32( vR2b, d );
		__m256i valid = _mm256_and_si256(
			_mm256_and_si256( _mm256_cmpgt_epi32( R2, vm1 ), _mm256_cmpgt_epi32( vl2, R2 ) ),
			_mm256_and_si256( _mm256_cmpgt_epi32( dg, vblo1 ), _mm256_cmpgt_epi32( vbhi1, dg ) ) );
		__m256i pot = _mm256_mullo_epi32( _mm256_min_epi32( vR1, R2 ), vmx );
		__m256i alive = _mm256_cmpgt_epi32(
			_mm256_add_epi32( _mm256_max_epi32( p, _mm256_add_epi32( v, vpen ) ), pot ), vL1 );
		__m256i ar = _mm256_add_epi32( _mm256_max_epi32( p, v ), vpen );
		__m256i gh = _mm256_sub_epi32( vehi1, dg ), gl = _mm256_sub_epi32( dg, velo1 );
		__m256i uh = _mm256_add_epi32(
			_mm256_add_epi32( ar, _mm256_mullo_epi32( gh, vext ) ),
			_mm256_mullo_epi32( _mm256_min_epi32( _mm256_sub_epi32( vR1, gh ), R2 ), vmx ) );
		__m256i ul = _mm256_add_epi32(
			_mm256_add_epi32( ar, _mm256_mullo_epi32( gl, vext ) ),
			_mm256_mullo_epi32( _mm256_min_epi32( vR1, _mm256_sub_epi32( R2, gl ) ), vmx ) );
		/* inside the candidate: the bound; outside it: alive at all */
		__m256i bh = _mm256_blendv_epi8( alive, _mm256_cmpgt_epi32( uh, vL1 ), _mm256_cmpgt_epi32( gh, zero ) );
		__m256i bl = _mm256_blendv_epi8( alive, _mm256_cmpgt_epi32( ul, vL1 ), _mm256_cmpgt_epi32( gl, zero ) );
		any = _mm256_or_si256( any, _mm256_and_si256( valid, alive ) );
		badhi = _mm256_or_si256( badhi, _mm256_and_si256( valid, bh ) );
		badlo = _mm256_or_si256( badlo, _mm256_and_si256( valid, bl ) );
		d = _mm256_add_epi32( d, one );
	}
	return( ( _mm256_testz_si256( any, any ) ? 0 : 1 ) | ( _mm256_testz_si256( badlo, badlo ) ? 0 : 2 )
	      | ( _mm256_testz_si256( badhi, badhi ) ? 0 : 4 ) );
}

/* the next shrink (a multiple of 8) to test between a certified one and one that failed: doubling,
   then bisection */
static inline int lband_nextcand( int ok, int bad )
{
	int c;
	if( bad - ok <= 8 ) return( ok );
	c = ok ? 2 * ok : 8;
	if( c >= bad ) c = ( ok + bad ) / 2 / 8 * 8;
	return( c );
}

#define LBAND_STEP 48    /* rows per run of the clipped/shrinking band fill */
static inline __attribute__((always_inline)) int lband_striped( double **amino_dynamicmtx, int lgth1, int lgth2,
                        unsigned char *u1, unsigned char *u2, int ithr, int lo, int hi, int store, int onetab,
                        int step, long long Lcut, int mx,
                        long long *maxwmpt, int *endalipt, int *endaljpt )
{
	int W0 = ( hi - lo + 1 + 7 ) / 8 * 8 + 8; /* no geometry is wider */
	int S, W, ghi, blo = lo, bhi = hi, lomin, cur = 0, stopped = 0, chunk, xmin, nx;
	int i, ib, s, l, c, code[0x100], letter[16], qcode[0x100], nq = 0, ncode, inv;
	int pen = penalty, ext = penalty_ex, maxwm = INT_MIN, endali = 0, endalj = 0, endpend = 0;
	int *P, *V, *Vn, *CS, *wmrow, *tabs, *lin, *codeL;
	size_t nextoff = 0, need;
	__m256i vmaxall, LM, lanebase;
	const __m256i NEGV = _mm256_set1_epi32( LBAND_NEG ), one = _mm256_set1_epi32( 1 );
	const __m256i vpen = _mm256_set1_epi32( pen ), vext = _mm256_set1_epi32( ext ), vthr = _mm256_set1_epi32( ithr );
	const __m256i up1 = _mm256_setr_epi32( 0, 0, 1, 2, 3, 4, 5, 6 ), up2 = _mm256_setr_epi32( 0, 0, 0, 1, 2, 3, 4, 5 );
	const __m256i dn1 = _mm256_setr_epi32( 1, 2, 3, 4, 5, 6, 7, 7 ), seven = _mm256_set1_epi32( 7 );
	const __m256i kh = _mm256_set1_epi32( KB_H ), kv = _mm256_set1_epi32( KB_V ), kst = _mm256_set1_epi32( KB_STOP );
	const __m256i lane = _mm256_setr_epi32( 0, 1, 2, 3, 4, 5, 6, 7 );
	for( c=0; c<0x100; c++ )
	{
		code[c] = -1;
		qcode[c] = -1;
	}
	ncode = 0;
	for( i=0; i<lgth2; i++ ) if( code[u2[i]] < 0 )
	{
		if( ncode == ( onetab ? 6 : 14 ) ) return( 0 );
		letter[ncode] = u2[i];
		code[u2[i]] = ncode++;
	}
	inv = onetab ? 7 : 15; /* code ncode: the zero past the last column; code inv: no cell (LBAND_NEG) */
	for( i=0; i<lgth1; i++ ) if( qcode[u1[i]] < 0 ) qcode[u1[i]] = nq++;
	/* codeL[x-xmin]: the code of column x; a slot's column lies in 1-(hi+7) .. lgth1-lo.  Column 0
	   and anything outside 1..lgth2 is not a cell (column lgth2 is the zero profile entry) */
	xmin = -( hi + 8 );
	nx = lgth1 - lo + 16 - xmin + 1;
	chunk = step ? step : lgth1;
	need = (size_t)W0 * 6 + (size_t)16 * nq + (size_t)8 * ( chunk + W0 / 8 + 2 ) + (size_t)nx + 64;
	if( need > lband_bufcap )
	{
		free( lband_buf );
		lband_buf = malloc( sizeof( int ) * need + 64 );
		lband_bufcap = lband_buf ? need : 0;
		if( !lband_buf ) return( 0 );
	}
	P = (int *)( ( (uintptr_t)lband_buf + 31 ) & ~(uintptr_t)31 );
	V = P + W0;
	Vn = V + W0;
	wmrow = Vn + W0;
	lin = wmrow + W0;
	tabs = lin + 2 * W0;
	CS = tabs + (size_t)16 * nq;
	codeL = CS + (size_t)8 * ( chunk + W0 / 8 + 2 );
	for( c=0; c<0x100; c++ ) if( qcode[c] >= 0 )
		for( l=0; l<16; l++ )
			tabs[qcode[c]*16+l] = ( l < ncode ) ? (int)amino_dynamicmtx[c][letter[l]] : ( l == inv ) ? LBAND_NEG : 0;
	for( i=0; i<nx; i++ )
	{
		int x = xmin + i;
		codeL[i] = ( x >= 1 && x < lgth2 ) ? code[u2[x]] : ( x == lgth2 ) ? ncode : inv;
	}
	/* the first geometry */
	if( step )
	{
		int rlo = lo > 1 - lgth2 ? lo : 1 - lgth2, rhi = step < lgth1 ? step : lgth1;
		if( rhi > hi ) rhi = hi;
		if( rhi < rlo ) rhi = rlo;
		W = ( rhi - rlo + 1 + 7 ) / 8 * 8;
		ghi = rlo + W - 1;
	}
	else /* the caller makes hi-lo+1 a multiple of 8: no padding slots */
	{
		W = hi - lo + 1;
		ghi = hi;
	}
	S = W / 8;
	lomin = ghi - W + 1;
	if( store )
	{
		int nsegmax = step ? lgth1 / step + 3 : 2;
		size_t nr = (size_t)W * ( ( step && step < lgth1 ? step : lgth1 ) + 1 );
		if( nr > ( (size_t)1 << 26 ) ) return( 0 ); /* as Lfill_int: past 256 MB leave it to the full fill */
		if( nr > lband_cap )
		{
			free( lband_rows );
			lband_rows = malloc( sizeof( int ) * nr + 32 );
			lband_cap = lband_rows ? nr : 0;
			if( !lband_rows ) return( 0 );
		}
		if( nsegmax > lband_segcap )
		{
			free( lband_segs );
			lband_segs = malloc( sizeof( lband_seg ) * nsegmax );
			lband_segcap = lband_segs ? nsegmax : 0;
			if( !lband_segs ) return( 0 );
		}
		if( lgth1 + 2 > lband_rowsegcap )
		{
			free( lband_rowseg );
			lband_rowseg = malloc( sizeof( int ) * ( lgth1 + 2 ) );
			lband_rowsegcap = lband_rowseg ? lgth1 + 2 : 0;
			if( !lband_rowseg ) return( 0 );
		}
		lband_lastrow = -1; /* nothing readable until the fill is complete */
		lband_segs[0].first = 0;
		lband_segs[0].hi = ghi;
		lband_segs[0].S = S;
		lband_segs[0].W = W;
		lband_segs[0].off = 0;
		lband_segs[0].inv = ( ( (unsigned long long)1 << 40 ) + S - 1 ) / S;
		lband_rowseg[0] = 0;
		nextoff = (size_t)W;
	}
	/* row 0: slot d is column j' = d-ghi; column 0 holds the value row 1 reads as prev[0];
	   row 1's vertical state of column j = 1-ghi+d is row 0's value at j-1 (Lfill_int's vm init) */
	for( s=0; s<S; s++ ) for( l=0; l<8; l++ )
	{
		int d = l * S + s, jj = d - ghi, v = LBAND_NEG, vv = LBAND_NEG;
		if( jj >= 0 && jj <= lgth2 )
			v = ( jj == 0 ) ? (int)amino_dynamicmtx[u2[0]][u1[0]]
			  : ( jj < lgth2 ) ? (int)amino_dynamicmtx[u1[0]][u2[jj]] : 0;
		jj = 1 - ghi + d;
		if( jj >= 1 && jj <= lgth2 ) vv = (int)amino_dynamicmtx[u1[0]][u2[jj-1]];
		P[s*8+l] = v;
		V[s*8+l] = vv;
		/* only filled cells and column 0 are ever read; LBAND_NEG * 4 would overflow */
		if( store ) lband_rows[s*8+l] = ( v == LBAND_NEG ) ? LBAND_NEG : v * 4;
	}
	lanebase = _mm256_mullo_epi32( lane, _mm256_set1_epi32( S ) );
	LM = NEGV;
	{
		__m256i cext = _mm256_mullo_epi32( lanebase, vext );
		for( s=0; s<S; s++ )
		{
			LM = _mm256_max_epi32( LM, _mm256_sub_epi32( _mm256_load_si256( (__m256i *)( P + s*8 ) ), cext ) );
			cext = _mm256_add_epi32( cext, vext );
		}
	}
	vmaxall = NEGV;
	i = 1;
	while( i <= lgth1 )
	{
		int ifirst = i;
		ib = ( step && i + step - 1 < lgth1 ) ? i + step - 1 : lgth1;
		if( step && i > 1 )
		{
			int i0 = i - 1, rlo, rhi, Wp;
			if( Lcut > 0 )
			{
				/* narrowing the band: how far each side of [blo, bhi] can come in (in steps of 8 diagonals) */
				int R1 = lgth1 - 1 - i0, R2base = lgth2 - 1 - i0 + ghi, wb = bhi - blo + 1;
				int first = 1, potent, res;
				int limlo = wb - 8, limhi = wb - 8, oklo = 0, okhi = 0, badlo, badhi, clo, chi;
				long long a0 = (long long)mx + ( ithr > 0 ? ithr : 0 );
				long long Kf = ( Lcut > a0 ) ? ( Lcut - a0 + mx - 1 ) / mx : 0;
				/* a history starting after row i0 can still reach Lcut */
				potent = ( (long long)lgth1 - 2 - i0 >= Kf );
				if( potent )
				{
					long long x = Kf + 2 + i0 - lgth2 - blo, y = (long long)bhi - ( (long long)lgth1 - 1 - Kf );
					if( x < limlo ) limlo = (int)( x < 0 ? 0 : x );
					if( y < limhi ) limhi = (int)( y < 0 ? 0 : y );
				}
				limlo = limlo < 0 ? 0 : limlo / 8 * 8;
				limhi = limhi < 0 ? 0 : limhi / 8 * 8;
				badlo = limlo + 8;
				badhi = limhi + 8;
				clo = lband_nextcand( 0, badlo );
				chi = lband_nextcand( 0, badhi );
				for( ; ; )
				{
					res = lband_sweep( P, V, S, ghi, blo, bhi, R1, R2base, lgth2, pen, ext, mx, (int)Lcut,
					                   blo + clo, bhi - chi );
					if( first && !( res & 1 ) && !potent ) /* no later cell reaches Lcut */
					{
						stopped = 1;
						break;
					}
					first = 0;
					if( clo > oklo )
					{
						if( res & 2 ) badlo = clo;
						else oklo = clo;
					}
					if( chi > okhi )
					{
						if( res & 4 ) badhi = chi;
						else okhi = chi;
					}
					clo = lband_nextcand( oklo, badlo );
					chi = lband_nextcand( okhi, badhi );
					if( clo == oklo && chi == okhi ) break;
				}
				if( stopped ) break;
				/* each side was certified alone; a smaller shrink is certified too */
				if( oklo + okhi > wb - 8 )
				{
					okhi = wb - 8 - oklo;
					if( okhi < 0 )
					{
						okhi = 0;
						oklo = wb - 8 > 0 ? wb - 8 : 0;
					}
				}
				blo += oklo;
				bhi -= okhi;
			}
			/* the geometry of rows i..ib */
			rlo = blo > i - lgth2 ? blo : i - lgth2;
			rhi = bhi < ib ? bhi : ib;
			if( rhi < rlo ) rhi = rlo;
			Wp = ( rhi - rlo + 1 + 7 ) / 8 * 8;
			if( rlo < ghi - W + 1 || rhi > ghi || Wp + ( W / 16 > 8 ? W / 16 : 8 ) <= W )
			{
				int nhi = rlo + Wp - 1, dl = ghi - nhi, nS = Wp / 8;
				for( l=0; l<8; l++ ) for( s=0; s<S; s++ )
				{
					lin[l*S+s] = P[s*8+l];
					lin[W0+l*S+s] = V[s*8+l];
				}
				for( l=0; l<8; l++ ) for( s=0; s<nS; s++ )
				{
					int d = l * nS + s + dl; /* the old slot of the same diagonal */
					P[s*8+l] = ( d >= 0 && d < W ) ? lin[d] : LBAND_NEG;
					V[s*8+l] = ( d >= 0 && d < W ) ? lin[W0+d] : LBAND_NEG;
				}
				ghi = nhi;
				W = Wp;
				S = nS;
				if( ghi - W + 1 < lomin ) lomin = ghi - W + 1;
				lanebase = _mm256_mullo_epi32( lane, _mm256_set1_epi32( S ) );
				LM = NEGV;
				{
					__m256i cext = _mm256_mullo_epi32( lanebase, vext );
					for( s=0; s<S; s++ )
					{
						LM = _mm256_max_epi32( LM,
						                       _mm256_sub_epi32( _mm256_load_si256( (__m256i *)( P + s*8 ) ), cext ) );
						cext = _mm256_add_epi32( cext, vext );
					}
				}
				if( store )
				{
					cur++;
					lband_segs[cur].first = i;
					lband_segs[cur].hi = ghi;
					lband_segs[cur].S = S;
					lband_segs[cur].W = W;
					lband_segs[cur].off = nextoff;
					lband_segs[cur].inv = ( ( (unsigned long long)1 << 40 ) + S - 1 ) / S;
				}
			}
		}
		if( store )
		{
			size_t nr = lband_segs[cur].off + (size_t)( ib - lband_segs[cur].first + 1 ) * W;
			if( nr > lband_cap )
			{
				size_t ncap = nr + nr / 2;
				int *np;
				if( nr > ( (size_t)1 << 26 ) ) return( 0 );
				if( ncap > ( (size_t)1 << 26 ) ) ncap = (size_t)1 << 26;
				np = realloc( lband_rows, sizeof( int ) * ncap + 32 );
				if( !np ) return( 0 );
				lband_rows = np;
				lband_cap = ncap;
			}
			nextoff = nr;
		}
		/* CS[e] lane l = code of column ifirst-ghi+e + l*S, e = 0 .. ib-ifirst+S-1 */
		{
			const int *cl = codeL + ( ifirst - ghi - xmin );
			int ne = ib - ifirst + S, e;
			for( e=0; e<ne; e++ ) for( l=0; l<8; l++ ) CS[(size_t)e*8+l] = cl[e + l*S];
		}
		for( ; i<=ib; i++ )
		{
			unsigned char rc = ( i < lgth1 ) ? u1[i] : u1[0]; /* last row: as Lfill_int */
			int dmax = ghi + lgth2 - i, d0 = ghi - i, rowmax, needwm = ( maxwm <= ithr );
			__m256i T0, T1, carry, e = NEGV, cext, cextpen, pos = lanebase;
			__m256i LMn = NEGV, res0 = NEGV, vmax = NEGV;
			__m256i vdmax = _mm256_set1_epi32( dmax + 1 );
			const int *Ci = CS + (size_t)( i - ifirst ) * 8;
			int *row = store ? lband_rows + lband_segs[cur].off + (size_t)( i - lband_segs[cur].first ) * W : NULL;
			int edge = ( dmax < W - 1 );
			if( store ) lband_rowseg[i] = cur;
			T0 = _mm256_loadu_si256( (__m256i *)( tabs + qcode[rc]*16 ) );
			T1 = onetab ? T0 : _mm256_loadu_si256( (__m256i *)( tabs + qcode[rc]*16 + 8 ) );
			/* exclusive prefix maximum of the previous row's lane maxima: the carry from lower lanes */
			carry = _mm256_blend_epi32( _mm256_permutevar8x32_epi32( LM, up1 ), NEGV, 1 );
			carry = _mm256_max_epi32( carry, _mm256_blend_epi32( _mm256_permutevar8x32_epi32( carry, up1 ), NEGV, 1 ) );
			carry = _mm256_max_epi32( carry, _mm256_blend_epi32( _mm256_permutevar8x32_epi32( carry, up2 ), NEGV, 3 ) );
			carry = _mm256_max_epi32( carry, _mm256_permute2x128_si256( NEGV, carry, 0x20 ) );
			cext = _mm256_mullo_epi32( lanebase, vext );
			cextpen = _mm256_add_epi32( cext, vpen );
			for( s=0; s<S; s++ )
			{
				__m256i a = _mm256_load_si256( (__m256i *)( P + s*8 ) );
				__m256i vmj = _mm256_load_si256( (__m256i *)( V + s*8 ) );
				__m256i cd = _mm256_loadu_si256( (const __m256i *)( Ci + (size_t)s * 8 ) );
				__m256i m = _mm256_max_epi32( e, carry ), g, wm, nv, sc, v, ch, cvt, wv;
				e = _mm256_max_epi32( e, _mm256_sub_epi32( a, cext ) );
				g = _mm256_add_epi32( m, cextpen );
				ch = _mm256_cmpgt_epi32( g, a );
				wm = _mm256_max_epi32( a, g );
				g = _mm256_add_epi32( vmj, vpen );
				cvt = _mm256_cmpgt_epi32( g, wm );
				wm = _mm256_max_epi32( wm, g );
				nv = _mm256_add_epi32( _mm256_max_epi32( a, vmj ), vext );
				if( s ) _mm256_store_si256( (__m256i *)( Vn + (s-1)*8 ), nv );
				else res0 = nv;
				/* only cells past column lgth2 can hold a real wm without being cells (left of column 1
				   every predecessor is empty) */
				wv = edge ? l11_select( NEGV, wm, _mm256_cmpgt_epi32( vdmax, pos ) ) : wm;
				vmax = _mm256_max_epi32( vmax, wv );
				if( store && needwm ) _mm256_store_si256( (__m256i *)( wmrow + s*8 ), wv );
				sc = _mm256_permutevar8x32_epi32( T0, cd );
				if( !onetab )
					sc = l11_select( sc, _mm256_permutevar8x32_epi32( T1, cd ), _mm256_cmpgt_epi32( cd, seven ) );
				v = _mm256_add_epi32( _mm256_max_epi32( wm, vthr ), sc ); /* code inv: about LBAND_NEG */
				_mm256_store_si256( (__m256i *)( P + s*8 ), v );
				if( store )
				{
					__m256i ij = _mm256_and_si256( ch, kh );
					ij = l11_select( ij, kv, cvt );
					ij = l11_select( ij, kst, _mm256_cmpgt_epi32( vthr, wm ) );
					/* storeu: lband_rows has only the alignment of malloc() */
					_mm256_storeu_si256( (__m256i *)( row + s*8 ), _mm256_or_si256( _mm256_slli_epi32( v, 2 ), ij ) );
				}
				LMn = _mm256_max_epi32( LMn, _mm256_sub_epi32( v, cext ) );
				cext = _mm256_add_epi32( cext, vext );
				cextpen = _mm256_add_epi32( cextpen, vext );
				pos = _mm256_add_epi32( pos, one );
			}
			/* slot l*S-1 of the next row's vertical state is lane l-1, position S-1 */
			_mm256_store_si256( (__m256i *)( Vn + (S-1)*8 ),
			                    _mm256_blend_epi32( _mm256_permutevar8x32_epi32( res0, dn1 ), NEGV, 0x80 ) );
			{
				int *tp = V;
				V = Vn;
				Vn = tp;
			}
			/* column 0 of this row (slot d0): the value the next row reads as prev[0] */
			if( d0 >= 0 && d0 < W )
			{
				int seed = ( i < lgth1 ) ? (int)amino_dynamicmtx[u2[0]][u1[i]] : 0;
				int sl = ( d0 % S ) * 8 + d0 / S;
				int q[8] __attribute__((aligned(32)));
				P[sl] = seed;
				if( store ) row[sl] = seed * 4;
				for( l=0; l<8; l++ ) q[l] = LBAND_NEG;
				q[d0 / S] = seed - d0 * ext;
				LMn = _mm256_max_epi32( LMn, _mm256_load_si256( (__m256i *)q ) );
			}
			LM = LMn;
			vmaxall = _mm256_max_epi32( vmaxall, vmax );
			if( !store ) continue;
			rowmax = l11_hmax( vmax );
			if( rowmax > maxwm )
			{
				maxwm = rowmax;
				endali = i;
				if( !needwm )
				{
					endpend = 1;
					continue;
				}
				endpend = 0;
				{
					/* the first column holding rowmax: the lowest lane with one, then its lowest position */
					unsigned any = 0;
					int ln;
					__m256i vr = _mm256_set1_epi32( rowmax );
					for( s=0; s<S; s++ )
					{
						__m256i eq = _mm256_cmpeq_epi32( _mm256_load_si256( (__m256i *)( wmrow + s*8 ) ), vr );
						any |= (unsigned)_mm256_movemask_ps( _mm256_castsi256_ps( eq ) );
					}
					ln = __builtin_ctz( any );
					for( s=0; wmrow[s*8+ln] != rowmax; s++ )
						;
					endalj = i - ghi + ln * S + s;
				}
			}
		}
	}
	if( store && endpend )
	{
		/* Once maxwm > ithr a clamped cell cannot hold it; wm = stored value - score elsewhere. */
		const lband_seg *g = lband_segs + lband_rowseg[endali];
		unsigned char rc = ( endali < lgth1 ) ? u1[endali] : u1[0];
		int *row = lband_rows + g->off + (size_t)( endali - g->first ) * g->W;
		int dmin = g->hi + 1 - endali, d;
		int dmx = ( g->hi + lgth2 - endali < g->W - 1 ) ? g->hi + lgth2 - endali : g->W - 1;
		for( d=( dmin > 0 ? dmin : 0 ); d<=dmx; d++ )
		{
			int sl = ( d % g->S ) * 8 + d / g->S, j = endali - g->hi + d;
			if( ( row[sl] >> 2 ) - ( ( j < lgth2 ) ? (int)amino_dynamicmtx[rc][u2[j]] : 0 ) == maxwm ) break;
		}
		endalj = endali - g->hi + d;
	}
	if( !store ) maxwm = l11_hmax( vmaxall );
	else
	{
		lband_lastrow = stopped ? i - 1 : lgth1;
		lband_lomin = lomin;
		lband_ext = ext;
		lband_v0 = (int)amino_dynamicmtx[u1[0]][u2[0]]; /* Lfill_int's lr_v0: row 0's column 0 before row 1 */
		*endalipt = endali;
		*endaljpt = endalj;
	}
	*maxwmpt = maxwm;
	return( 1 );
}

/* the letters of seq2 decide the table width; at most 14 */
static int lband_onetab( unsigned char *u2, int lgth2 )
{
	unsigned char seen[0x100] = { 0 };
	int i, n = 0;
	for( i=0; i<lgth2; i++ ) if( !seen[u2[i]] )
	{
		seen[u2[i]] = 1;
		n++;
	}
	return( n <= 6 );
}

/* the raw maximum over the diagonals lo..hi (hi-lo+1 a multiple of 8; the band may lie anywhere) */
static int lband_score( double **amino_dynamicmtx, int lgth1, int lgth2, unsigned char *u1, unsigned char *u2,
                        int ithr, int lo, int hi, long long *maxwmpt )
{
	if( lband_onetab( u2, lgth2 ) )
		return( lband_striped( amino_dynamicmtx, lgth1, lgth2, u1, u2, ithr, lo, hi, 0, 1, 0, 0, 0,
		                       maxwmpt, NULL, NULL ) );
	return( lband_striped( amino_dynamicmtx, lgth1, lgth2, u1, u2, ithr, lo, hi, 0, 0, 0, 0, 0,
	                       maxwmpt, NULL, NULL ) );
}

/* the fill with traceback over lo <= 0 <= hi; step, Lcut, mx: see lband_striped */
static int lband_fill( double **amino_dynamicmtx, int lgth1, int lgth2, unsigned char *u1, unsigned char *u2,
                       int ithr, int lo, int hi, int step, long long Lcut, int mx,
                       long long *maxwmpt, int *endalipt, int *endaljpt )
{
	if( lband_onetab( u2, lgth2 ) )
		return( lband_striped( amino_dynamicmtx, lgth1, lgth2, u1, u2, ithr, lo, hi, 1, 1, step, Lcut, mx,
		                       maxwmpt, endalipt, endaljpt ) );
	return( lband_striped( amino_dynamicmtx, lgth1, lgth2, u1, u2, ithr, lo, hi, 1, 0, step, Lcut, mx,
	                       maxwmpt, endalipt, endaljpt ) );
}

/* lres_hk()/lres_vmp() and kb_ijv()/kb_isstop() over the striped band rows.  The replay scans
   every stored value of the row or column: values outside the cells a winning history can use
   are never above the full fill's (see "Narrowing the band"), so the first maximum is the full fill's. */
static int lband_hk( int i, int j )
{
	int hi1 = lband_segs[lband_rowseg[i-1]].hi;
	int k0 = ( i-1-hi1 > 0 ) ? i-1-hi1 : 0, jj, tbest = lband_rv( i-1, k0 ), tbestk = k0;
	for( jj=k0+2; jj<=j; jj++ )
	{
		int q = lband_rv( i-1, jj-2 ) - ( jj-2 ) * lband_ext;
		if( q > tbest )
		{
			tbest = q;
			tbestk = jj-2;
		}
	}
	return( tbestk );
}

static int lband_vmp( int i, int j )
{
	/* column j-1 has no stored cell above row j-1+lband_lomin */
	int q0 = ( j-1+lband_lomin > 0 ) ? j-1+lband_lomin : 0, r;
	int vm = q0 ? LBAND_NEG : ( j == 1 ) ? lband_v0 : lband_rv( 0, j-1 ), vmp = q0;
	for( r=q0+1; r<i; r++ )
	{
		int p = lband_rv( r-1, j-1 );
		if( p > vm )
		{
			vm = p;
			vmp = r-1;
		}
		vm += lband_ext;
	}
	return( vmp );
}

static int lband_kind( int i, int j )
{
	int x = lband_word( i, j );
	if( x == LBAND_NEGENC ) return( KB_STOP ); /* never on the path (the certificate) */
	return( x & 3 );
}

static int lband_ijv( int i, int j, int lstop )
{
	if( i <= 0 || j <= 0 ) return( lstop );
	switch( lband_kind( i, j ) )
	{
		case KB_H: return( -( j - lband_hk( i, j ) ) );
		case KB_V: return( i - lband_vmp( i, j ) );
		case KB_STOP: return( lstop );
		default: return( 0 );
	}
}

static int lband_isstop( int i, int j )
{
	return( i <= 0 || j <= 0 || lband_kind( i, j ) == KB_STOP );
}

#define LBAND_W 32       /* half-width of the first band around [min(0,D), max(0,D)] */
#define LBAND_WK 16      /* half-width of the first band around the diagonal sharing the most k-mers */
#define LBAND_MINVOTE 4  /* fewer shared k-mers on the best diagonal: no nomination */
/* Measured costs relative to a cell of Lfill_kb(): a slot of the score-only band, and a slot
   of the band with traceback.  A pair takes the band when the cells of its certificate band
   cost less than LBAND_REFILL of the full fill; the band around [min(0,D), max(0,D)] is tried
   when the nominated one left more than LBAND_RETRY of the cells and costs less than
   LBAND_FIRSTMAX of the full fill.  The result is the full fill's either way; only the time
   changes. */
#define LBAND_COST1 0.55
#define LBAND_COST2 0.95
#define LBAND_REFILL 0.9
#define LBAND_RETRY 0.5
#define LBAND_FIRSTMAX 0.2
/* Cells of an lgth1 x lgth2 fill with lo <= i-j <= hi (i in 1..lgth1, j in 1..lgth2). */
static double lband_cells( int lgth1, int lgth2, long long lo, long long hi )
{
	double n = 0;
	int i;
	for( i=1; i<=lgth1; i++ )
	{
		long long a = i - hi, b = i - lo;
		if( a < 1 ) a = 1;
		if( b > lgth2 ) b = lgth2;
		if( b >= a ) n += (double)( b - a + 1 );
	}
	return( n );
}

/*
 * The diagonal i-j on which the two sequences share the most 6-mers: every position of seq2
 * votes for the last equal 6-mer of seq1.  It only nominates where the first band is put; any
 * band's maximum is a valid L.
 */
#define LBAND_KMER 6
static TLS int *lband_kmer_tab = NULL, *lband_kmer_votes = NULL;
static TLS int lband_kmer_gen = 0, lband_kmer_votecap = 0;
static int lband_vote( unsigned char *u1, int lgth1, unsigned char *u2, int lgth2, int *nvpt )
{
	int i, j, h, best = 0, nbest = 0, *pos, *stamp;
	*nvpt = 0;
	if( lgth1 < LBAND_KMER || lgth2 < LBAND_KMER ) return( 0 );
	if( !lband_kmer_tab )
	{
		lband_kmer_tab = calloc( 8192, sizeof( int ) );
		if( !lband_kmer_tab ) return( 0 );
		lband_kmer_gen = 0;
	}
	if( lgth1 + lgth2 + 1 > lband_kmer_votecap )
	{
		free( lband_kmer_votes );
		lband_kmer_votes = malloc( sizeof( int ) * 2 * ( (size_t)lgth1 + lgth2 + 1 ) );
		lband_kmer_votecap = lband_kmer_votes ? 2 * ( lgth1 + lgth2 + 1 ) : 0;
		if( !lband_kmer_votes ) return( 0 );
	}
	pos = lband_kmer_tab;
	stamp = lband_kmer_tab + 4096;
	if( ++lband_kmer_gen == INT_MAX )
	{
		memset( stamp, 0, sizeof( int ) * 4096 );
		lband_kmer_gen = 1;
	}
	for( i=0, h=0; i<lgth1; i++ )
	{
		h = ( ( h << 2 ) | ( ( u1[i] >> 1 ) & 3 ) ) & 0xfff;
		if( i >= LBAND_KMER - 1 )
		{
			pos[h] = i - ( LBAND_KMER - 1 );
			stamp[h] = lband_kmer_gen;
		}
	}
	memset( lband_kmer_votes, 0, sizeof( int ) * ( (size_t)lgth1 + lgth2 + 1 ) );
	for( j=0, h=0; j<lgth2; j++ )
	{
		h = ( ( h << 2 ) | ( ( u2[j] >> 1 ) & 3 ) ) & 0xfff;
		if( j >= LBAND_KMER - 1 && stamp[h] == lband_kmer_gen )
		{
			int j0 = j - ( LBAND_KMER - 1 ), i0 = pos[h], v;
			if( memcmp( u1 + i0, u2 + j0, LBAND_KMER ) ) continue;
			v = ++lband_kmer_votes[i0 - j0 + lgth2];
			if( v > nbest )
			{
				nbest = v;
				best = i0 - j0;
			}
		}
	}
	*nvpt = nbest;
	return( best );
}

/* Set while lband_selfcheck() runs L__align11(): 1 for the reference run, in which lband_try()
   declines, 2 for the run that is compared with it. */
static TLS int lband_selfcheck_run = 0;
static TLS long long lband_lastL = -1; /* the lower bound L of the last lband_try(), for the self-check */
/*
 * The banded fill of one pair; see the top of this section for the argument.
 *  1. M (mx) is the largest substitution score over all ordered pairs of letters that occur in
 *     the two sequences, which covers the reversed access of column 0.  The band is not tried
 *     unless pen, ext <= 0, M > 0 and T <= M.
 *  2. L is the raw maximum of a score-only band (lband_score()): around the diagonal that
 *     lband_vote() nominates and, when that leaves a wide band, around [min(0,D), max(0,D)].
 *     The band is not tried unless L > max(T,0).
 *  3. With K = ceil(L/M) and r = min(lgth1,lgth2) - K the fill with traceback (lband_fill())
 *     starts from the diagonals min(0,D)-r .. max(0,D)+r and narrows that band between runs of
 *     rows as "Narrowing the band" allows.
 * Returns 1 with the fill done (lband_ijv() and lband_isstop() then serve the traceback), or 0
 * having left nothing the caller uses; the caller then fills the whole matrix.
 */
static int lband_try( double **amino_dynamicmtx, double **n_dynamicmtx, double scoreoffset,
                      char *s1, char *s2, int lgth1, int lgth2,
                      double *maxwmpt, int *endalipt, int *endaljpt )
{
	int c, k, n = lgth1 < lgth2 ? lgth1 : lgth2, d = lgth1 - lgth2, mx = 0, ithr, nv = 0, dk, ok, retry;
	long long lo, hi, w = LBAND_W, kk, r, L = LLONG_MIN, m;
	unsigned char *u1 = (unsigned char *)s1, *u2 = (unsigned char *)s2, used[0x100];
	double full = (double)lgth1 * lgth2;
	lband_lastL = -1;
	if( MAFFT_SELFCHECK && lband_selfcheck_run == 1 ) return( 0 );
	if( penalty > 0 || penalty_ex > 0 ) return( 0 );
	if( n < 4 * LBAND_W ) return( 0 );
	if( !lfill_prepare( amino_dynamicmtx, n_dynamicmtx, scoreoffset, u1, u2, lgth1, lgth2, &ithr, used ) )
		return( 0 );
	for( c=0; c<0x100; c++ ) if( used[c] ) for( k=0; k<0x100; k++ ) if( used[k] )
	{
		if( (int)amino_dynamicmtx[c][k] > mx ) mx = (int)amino_dynamicmtx[c][k];
	}
	if( mx <= 0 || ithr > mx ) return( 0 );
	/* A first band only supplies L: its raw maximum is the score of a history.  The striped
	   kernel takes a multiple of 8 diagonals, so hi is rounded up (any band gives a valid L). */
	dk = lband_vote( u1, lgth1, u2, lgth2, &nv );
	if( nv >= LBAND_MINVOTE )
	{
		lo = dk - LBAND_WK;
		hi = dk + LBAND_WK;
		hi += ( 8 - ( hi - lo + 1 ) % 8 ) % 8;
		ok = lband_score( amino_dynamicmtx, lgth1, lgth2, u1, u2, ithr, (int)lo, (int)hi, &m );
		if( !ok ) return( 0 );
		L = m;
	}
	retry = 1;
	if( L > ( ithr > 0 ? ithr : 0 ) && ( kk = ( L + mx - 1 ) / mx ) >= 1 && kk <= n )
	{
		r = n - kk;
		retry = ( lband_cells( lgth1, lgth2, ( d < 0 ? d : 0 ) - r, ( d > 0 ? d : 0 ) + r ) > LBAND_RETRY * full );
	}
	lo = ( d < 0 ? d : 0 ) - w;
	hi = ( d > 0 ? d : 0 ) + w;
	hi += ( 8 - ( hi - lo + 1 ) % 8 ) % 8;
	if( retry && LBAND_COST1 * (double)lgth1 * ( hi - lo + 1 ) > LBAND_FIRSTMAX * full ) retry = 0;
	/* the self-check runs this band for every pair, to compare it with the row-major fill, but
	   uses it only where a normal build would: both then fill the same band */
	if( MAFFT_SELFCHECK || retry )
	{
		ok = lband_score( amino_dynamicmtx, lgth1, lgth2, u1, u2, ithr, (int)lo, (int)hi, &m );
		if( !ok ) return( 0 );
		if( MAFFT_SELFCHECK )
		{
			long long mm;
			if( lband_score_rowmajor( amino_dynamicmtx, n_dynamicmtx, scoreoffset, s1, s2, lgth1, lgth2,
			                          (int)lo, (int)hi, &mm ) && mm != m )
				SELFCHECK_FAIL( "striped band score %lld, row-major %lld", m, mm );
		}
		if( retry && m > L ) L = m;
	}
	if( L <= ( ithr > 0 ? ithr : 0 ) ) return( 0 );
	lband_lastL = L;
	kk = ( L + mx - 1 ) / mx;
	if( kk < 1 || kk > n ) return( 0 );
	r = n - kk;
	lo = ( d < 0 ? d : 0 ) - r;
	hi = ( d > 0 ? d : 0 ) + r;
	/* the self-check takes every certificate band, however wide */
	if( !MAFFT_SELFCHECK && LBAND_COST2 * lband_cells( lgth1, lgth2, lo, hi ) > LBAND_REFILL * full ) return( 0 );
	ok = lband_fill( amino_dynamicmtx, lgth1, lgth2, u1, u2, ithr, (int)lo, (int)hi, LBAND_STEP, L, mx,
	                 &m, endalipt, endaljpt );
	if( !ok ) return( 0 );
	if( m < L )
	{
		/* cannot happen: the history that scored L lies inside every band the certificate allows */
		if( MAFFT_SELFCHECK ) SELFCHECK_FAIL( "band maximum %lld below its lower bound %lld", m, L );
		return( 0 );
	}
	*maxwmpt = (double)m;
	return( 1 );
}

/*
 * The self-check of the banded fill: the pair is aligned twice, without and with the band, and
 * the two results (score, offsets, aligned strings) must be identical.  It runs inside the
 * checked run of l11_selfcheck(), which has the result of the original code.
 */

static double lband_selfcheck( double **n_dynamicmtx, double scoreoffset, char **seq1, char **seq2, int alloclen,
                               int *off1pt, int *off2pt )
{
	char *a1 = l11_copy( seq1[0] ), *a2 = l11_copy( seq2[0] ), *r1, *r2;
	int o1, o2, p1, p2;
	double v0, v1;
	lband_lastL = -1;
	lband_selfcheck_run = 1;
	v0 = L__align11( n_dynamicmtx, scoreoffset, seq1, seq2, alloclen, &o1, &o2 );
	r1 = l11_copy( seq1[0] );
	r2 = l11_copy( seq2[0] );
	strcpy( seq1[0], a1 );
	strcpy( seq2[0], a2 );
	lband_selfcheck_run = 2;
	v1 = L__align11( n_dynamicmtx, scoreoffset, seq1, seq2, alloclen, &p1, &p2 );
	lband_selfcheck_run = 0;
	if( lband_lastL > 0 && (double)lband_lastL > v0 ) /* -1: no first band ran; a real bound is positive */
		SELFCHECK_FAIL( "first-band score %lld above the full fill's %.17g", lband_lastL, v0 );
	if( memcmp( &v0, &v1, sizeof( double ) ) || o1 != p1 || o2 != p2
	 || strcmp( r1, seq1[0] ) || strcmp( r2, seq2[0] ) )
		SELFCHECK_FAIL( "banded fill differs (score %.17g vs %.17g, offsets %d,%d vs %d,%d)",
		                v0, v1, o1, o2, p1, p2 );
	free( a1 );
	free( a2 );
	free( r1 );
	free( r2 );
	*off1pt = p1;
	*off2pt = p2;
	return( v1 );
}

static void lband_release( void )
{
	free( lband_rows );
	free( lband_buf );
	free( lband_segs );
	free( lband_rowseg );
	free( lband_kmer_tab );
	free( lband_kmer_votes );
	lband_rows = NULL;
	lband_buf = NULL;
	lband_segs = NULL;
	lband_rowseg = NULL;
	lband_kmer_tab = NULL;
	lband_kmer_votes = NULL;
	lband_cap = 0;
	lband_bufcap = 0;
	lband_segcap = 0;
	lband_rowsegcap = 0;
	lband_kmer_votecap = 0;
	lband_lastrow = -1;
}

#include "mltaln.h"

#define SEGMENTSIZE 150
#define TMPTMPTMP 0

#define DEBUG 0

void keika( char *str, int current, int all )
{
	if( current == 0 )
		fprintf( stderr, "%s :         ", str );

		fprintf( stderr, "\b\b\b\b\b\b\b\b" );
		fprintf( stderr, "%3d /%3d", current+1, all+1 );

	if( current+1 == all )
		fprintf( stderr, "\b\b\b\b\b\b\b\bdone.     \n" );
}

double maxItch( double *soukan, int size )
{
	int i;
	double value = 0.0;
	double cand;
	for( i=0; i<size; i++ ) 
		if( ( cand = soukan[i] ) > value ) value = cand;
	return( value );
}

void calcNaiseki( Fukusosuu *value, Fukusosuu *x, Fukusosuu *y )
{
	value->R =  x->R * y->R + x->I * y->I;
	value->I = -x->R * y->I + x->I * y->R;
}

Fukusosuu *AllocateFukusosuuVec( int l1 )
{
	Fukusosuu *value;
	value = (Fukusosuu *)calloc( l1, sizeof( Fukusosuu ) );
	if( !value )
	{
		fprintf( stderr, "Cannot allocate %d FukusosuuVec\n", l1 );
		return( NULL );
	}
	return( value );
}
	
Fukusosuu **AllocateFukusosuuMtx( int l1, int l2 )
{
	Fukusosuu **value;
	int j;
//	fprintf( stderr, "allocating %d x %d FukusosuuMtx\n", l1, l2 );
	value = (Fukusosuu **)calloc( l1+1, sizeof( Fukusosuu * ) );
	if( !value ) 
	{
		fprintf( stderr, "Cannot allocate %d x %d FukusosuuVecMtx\n", l1, l2 );
		exit( 1 );
	}
	for( j=0; j<l1; j++ ) 
	{
		value[j] = AllocateFukusosuuVec( l2 );
		if( !value[j] )
		{
			fprintf( stderr, "Cannot allocate %d x %d FukusosuuVecMtx\n", l1, l2 );
			exit( 1 );
		}
	}
	value[l1] = NULL;
	return( value );
}

Fukusosuu ***AllocateFukusosuuCub( int l1, int l2, int l3 )
{
	Fukusosuu ***value;
	int i;
	value = calloc( l1+1, sizeof( Fukusosuu ** ) );
	if( !value ) ErrorExit( "Cannot allocate Fukusosuu" );
	for( i=0; i<l1; i++ ) value[i] = AllocateFukusosuuMtx( l2, l3 );
	value[l1] = NULL;
	return( value );
}

void FreeFukusosuuVec( Fukusosuu *vec )
{
	free( (void *)vec );
}

void FreeFukusosuuMtx( Fukusosuu **mtx )
{
	int i;

	for( i=0; mtx[i]; i++ ) 
		free( (void *)mtx[i] );
	free( (void *)mtx );
}

int getKouho( int *kouho, int nkouho, double *soukan, int nlen2 )
{
	int i, j;
	int nlen4 = nlen2 / 2;
	double max;
	double tmp;
	int ikouho = 0; // by D.Mathog, iinoka?
	for( j=0; j<nkouho; j++ ) 
	{
		max = -9999.9;
		for( i=0; i<nlen2; i++ ) 
		{
			if( ( tmp = soukan[i] ) > max )
			{
				ikouho = i;
				max = tmp;
			}
		}
#if 0
		if( max < 0.15 )
		{
			break;
		}
#endif
#if 0
		fprintf( stderr, "Kouho No.%d, pos=%d, score=%f, lag=%d\n", j, ikouho, soukan[ikouho], ikouho-nlen4 );
#endif
		soukan[ikouho] = -9999.9;
		kouho[j] = ( ikouho - nlen4 );
	}
	return( j );
}

void zurasu2( int lag, int    clus1, int    clus2, 
                       char  **seq1, char  **seq2, 
		 			   char **aseq1, char **aseq2 )
{
	int i;
#if 0
	fprintf( stderr, "### lag = %d\n", lag );
#endif
	if( lag > 0 )
	{
		for( i=0; i<clus1; i++ ) aseq1[i] = seq1[i];
		for( i=0; i<clus2; i++ ) aseq2[i] = seq2[i]+lag;
	}
	else
	{
		for( i=0; i<clus1; i++ ) aseq1[i] = seq1[i]-lag;
		for( i=0; i<clus2; i++ ) aseq2[i] = seq2[i];
	}
}

void zurasu( int lag, int    clus1, int    clus2, 
                      char  **seq1, char  **seq2, 
					  char **aseq1, char **aseq2 )
{
	int i;
#if DEBUG
	fprintf( stderr, "lag = %d\n", lag );
#endif
	if( lag > 0 )
	{
		for( i=0; i<clus1; i++ ) strcpy( aseq1[i], seq1[i] );
		for( i=0; i<clus2; i++ ) strcpy( aseq2[i], seq2[i]+lag );
	}
	else
	{
		for( i=0; i<clus1; i++ ) strcpy( aseq1[i], seq1[i]-lag );
		for( i=0; i<clus2; i++ ) strcpy( aseq2[i], seq2[i] );
	}
}


/*
 * alignableReagion() needs, for every column, the profile of each group: the sum of eff[j] over
 * the sequences j that have a given character there.  The original loop builds the two profiles
 * of one column, uses them, and goes on to the next column, so every step reads another
 * sequence.  The functions below build the profiles of all columns first, one sequence at a
 * time, in ar_cprf: one row of len doubles for each bin among 0 .. 25 that occurs, for group 1
 * and then for group 2.  Every cell still receives its eff[j] in ascending j, starting from
 * +0.0, and ar_stra() adds the products of the original site score in the original order, so
 * stra[] is the same in every bit.
 */
static TLS double *ar_cprf = NULL;
static TLS size_t ar_ccap = 0;

#if defined(MAFFT_AVX2)
/*
 * Bit k of the result is set when byte k of v is one of a, c, g, t, '-'.  The low four bits of
 * these five characters differ, and vlut[x & 15] == x holds for them only.
 */
static inline unsigned int ar_dna5_mask( __m256i v )
{
	const __m256i vlut = _mm256_setr_epi8(
		1, 'a', 1, 'c', 't', 1, 1, 'g', 1, 1, 1, 1, 1, '-', 1, 1,
		1, 'a', 1, 'c', 't', 1, 1, 'g', 1, 1, 1, 1, 1, '-', 1, 1 );
	__m256i expect = _mm256_shuffle_epi8( vlut, _mm256_and_si256( v, _mm256_set1_epi8( 0x0f ) ) );
	return( (unsigned int)_mm256_movemask_epi8( _mm256_cmpeq_epi8( v, expect ) ) );
}
#endif

#if defined(MAFFT_AVX2_PATHS)
/*
 * The cell of row ci at column q of the current tile (see ar_accum_avx2): for the five rows of
 * a, c, g, t and '-' a cell of t8, for another row the cell of cp itself, NULL for ci < 0.
 */
static inline double *ar_tile_cell( double t8[8][128], double *cp, int len, int i0, int q, int ci, const int b5[5] )
{
	if( ci == b5[0] ) return( &t8[1][q] );
	if( ci == b5[1] ) return( &t8[3][q] );
	if( ci == b5[2] ) return( &t8[7][q] );
	if( ci == b5[3] ) return( &t8[4][q] );
	if( ci == b5[4] ) return( &t8[5][q] );
	if( ci >= 0 ) return( cp + (size_t)ci * len + i0 + q );
	return( NULL );
}

/*
 * The profile rows cp[] of one group of nucleotide sequences.  Called when eff[] is finite and
 * not negative and a, c, g, t and '-' have five different rows b5[0 .. 4]; these five rows are
 * written completely, the other rows must be zero on entry.  sdna5[j] != 0 says that sequence j
 * consists of these five characters only (sdna5 may be NULL).
 *
 * The columns are processed in tiles of 128.  The five rows of a tile are accumulated in t8,
 * which fits in the first-level cache, and are then copied to cp.  The row of t8 is the low three
 * bits of the character (a=1, c=3, g=7, t=4, '-'=5), used only for bytes known to be one of the
 * five; other characters go through cidx[] (ar_tile_cell).  Each tile is split into chunks of 32
 * columns:
 *
 *   - A chunk in which all sequences are equal: the cell of the common character receives
 *     tot_eff, which is 0.0 + eff[0] + eff[1] + ..., the very additions the cell would receive.
 *   - A chunk with at most 12 columns in which the sequences differ: the other columns as above,
 *     these columns one sequence after another, in ascending j.
 *   - Any other chunk, and the columns after the last whole chunk: one sequence after another,
 *     in ascending j; 32 gaps in a row are added with vector instructions.
 *
 * In every case a cell receives the eff[j] of its sequences in ascending j, so it has the value
 * of the plain loop cp[cidx[seq[j][i]]][i] += eff[j] in every bit.  (For a single sequence the
 * cell is set to eff[0], which is 0.0 + eff[0] because eff[0] is not -0.0.)
 */
static void ar_accum_avx2( double *cp, char **seq, double *eff, const unsigned char *sdna5, int clus, int len,
                           const int *cidx, const int b5[5] )
{
	const __m256i vch4 = _mm256_set1_epi8( '-' );
	static const int dmap[5] = { 1, 3, 7, 4, 5 }; /* the row of t8 for a, c, g, t, '-' */
	double t8[8][128] __attribute__((aligned(32)));
	double tot_eff = 0.0;
	double *cell;
	int i0, j, k, g, off, q;

	for( j=0; j<clus; j++ ) tot_eff += eff[j];

	if( clus == 1 )
	{
		const unsigned char *s0 = (const unsigned char *)seq[0];
		double e0 = eff[0];
		int j0_dna5 = ( sdna5 && sdna5[0] );
		for( i0=0; i0<len; i0+=128 )
		{
			int w = len - i0;
			if( w > 128 ) w = 128;
			memset( t8, 0, sizeof( t8 ) );
			if( j0_dna5 )
			{
				for( q=0; q<w; q++ ) t8[s0[i0+q] & 7][q] = e0;
			}
			else
			{
				for( q=0; q<w; q++ )
				{
					cell = ar_tile_cell( t8, cp, len, i0, q, cidx[s0[i0+q]], b5 );
					if( cell ) *cell = e0;
				}
			}
			for( k=0; k<5; k++ ) memcpy( cp + (size_t)b5[k] * len + i0, t8[dmap[k]], sizeof( double ) * (size_t)w );
		}
		return;
	}

	for( i0=0; i0<len; i0+=128 )
	{
		int w = len - i0;
		int nvar[4] = { 32, 32, 32, 32 }; /* per chunk: the number of columns in which the sequences differ */
		int any_dense = 0;
		if( w > 128 ) w = 128;
		memset( t8, 0, sizeof( t8 ) );

		for( off=0; off+32<=w; off+=32 )
		{
			const unsigned char *s0 = (const unsigned char *)seq[0] + i0 + off;
			__m256i ref = _mm256_loadu_si256( (const __m256i *)s0 );
			__m256i eq = _mm256_set1_epi8( -1 );
			unsigned int m = 0xFFFFFFFFu; /* bit q: all sequences read so far equal sequence 0 in column q */
			int nv = 0;
			for( j=1; j<clus; j++ )
			{
				__m256i v = _mm256_loadu_si256( (const __m256i *)( seq[j] + i0 + off ) );
				eq = _mm256_and_si256( eq, _mm256_cmpeq_epi8( v, ref ) );
				if( ( j & 3 ) == 0 || j == clus - 1 )
				{
					m = (unsigned int)_mm256_movemask_epi8( eq );
					nv = 32 - __builtin_popcount( m );
					if( nv > 12 ) break;
				}
			}
			nvar[off >> 5] = nv;

			if( nv == 0 )
			{
				if( ( sdna5 && sdna5[0] ) || ar_dna5_mask( ref ) == 0xFFFFFFFFu )
				{
					for( q=0; q<32; q++ ) t8[s0[q] & 7][off + q] = tot_eff;
				}
				else
				{
					for( q=0; q<32; q++ )
					{
						cell = ar_tile_cell( t8, cp, len, i0, off + q, cidx[s0[q]], b5 );
						if( cell ) *cell = tot_eff;
					}
				}
			}
			else if( nv <= 12 )
			{
				int cols[12], nc = 0;
				unsigned int vm = ~m;
				/* the columns in which all sequences are equal */
				if( ( sdna5 && sdna5[0] ) || ar_dna5_mask( ref ) == 0xFFFFFFFFu )
				{
					for( q=0; q<32; q++ ) if( ( m >> q ) & 1u ) t8[s0[q] & 7][off + q] = tot_eff;
				}
				else
				{
					for( q=0; q<32; q++ ) if( ( m >> q ) & 1u )
					{
						cell = ar_tile_cell( t8, cp, len, i0, off + q, cidx[s0[q]], b5 );
						if( cell ) *cell = tot_eff;
					}
				}
				/* the other columns */
				for( ; vm; vm&=vm-1 ) cols[nc++] = off + __builtin_ctz( vm );
				for( j=0; j<clus; j++ )
				{
					const unsigned char *s = (const unsigned char *)seq[j] + i0;
					double e = eff[j];
					if( sdna5 && sdna5[j] )
					{
						for( q=0; q<nc; q++ ) { int c = cols[q]; t8[s[c] & 7][c] += e; }
					}
					else
					{
						for( q=0; q<nc; q++ )
						{
							cell = ar_tile_cell( t8, cp, len, i0, cols[q], cidx[s[cols[q]]], b5 );
							if( cell ) *cell += e;
						}
					}
				}
			}
			else
				any_dense = 1;
		}

		if( any_dense || ( w & 31 ) )
		{
			for( j=0; j<clus; j++ )
			{
				const unsigned char *s = (const unsigned char *)seq[j] + i0;
				double e = eff[j];
				__m256d ve = _mm256_set1_pd( e );
				int j_dna5 = ( sdna5 && sdna5[j] );
				for( off=0; off+32<=w; off+=32 )
				{
					__m256i v;
					if( nvar[off >> 5] <= 12 ) continue;
					v = _mm256_loadu_si256( (const __m256i *)( s + off ) );
					if( (unsigned int)_mm256_movemask_epi8( _mm256_cmpeq_epi8( v, vch4 ) ) == 0xFFFFFFFFu )
					{
						double *p = t8[5] + off;
						for( g=0; g<32; g+=4 ) _mm256_store_pd( p + g, _mm256_add_pd( _mm256_load_pd( p + g ), ve ) );
						continue;
					}
					if( j_dna5 || ar_dna5_mask( v ) == 0xFFFFFFFFu )
					{
						for( q=off; q<off+32; q+=4 )
						{
							t8[s[q+0] & 7][q+0] += e;
							t8[s[q+1] & 7][q+1] += e;
							t8[s[q+2] & 7][q+2] += e;
							t8[s[q+3] & 7][q+3] += e;
						}
					}
					else
					{
						for( q=off; q<off+32; q++ )
						{
							cell = ar_tile_cell( t8, cp, len, i0, q, cidx[s[q]], b5 );
							if( cell ) *cell += e;
						}
					}
				}
				if( j_dna5 )
				{
					for( ; off<w; off++ ) t8[s[off] & 7][off] += e;
				}
				else
				{
					for( ; off<w; off++ )
					{
						cell = ar_tile_cell( t8, cp, len, i0, off, cidx[s[off]], b5 );
						if( cell ) *cell += e;
					}
				}
			}
		}
		for( k=0; k<5; k++ ) memcpy( cp + (size_t)b5[k] * len + i0, t8[dmap[k]], sizeof( double ) * (size_t)w );
	}
}

/* MAFFT_SELFCHECK: the profile rows in ar_cprf against the plain loop over the sequences. */
static void ar_accum_check( char **seq1, char **seq2, double *eff1, double *eff2, int clus1, int clus2,
                            int len, int nu, const int *cidx )
{
	size_t tot = (size_t)len * (size_t)nu * 2;
	double *ref = calloc( tot + 1, sizeof( double ) );
	int i, j;

	if( !ref ) ErrorExit( "Cannot allocate memory." );
	for( j=0; j<clus1+clus2; j++ )
	{
		unsigned char *s = (unsigned char *)( j < clus1 ? seq1[j] : seq2[j-clus1] );
		double *rcp = ( j < clus1 ) ? ref : ref + (size_t)len * nu;
		double e = ( j < clus1 ) ? eff1[j] : eff2[j-clus1];
		for( i=0; i<len; i++ )
		{
			int ci = cidx[s[i]];
			if( ci >= 0 ) rcp[(size_t)ci*len+i] += e;
		}
	}
	if( memcmp( ar_cprf, ref, sizeof( double ) * tot ) )
		SELFCHECK_FAIL( "profiles of %d + %d sequences, %d columns, %d rows", clus1, clus2, len, nu );
	free( ref );
}
#endif

/* 1 when every weight is finite and not negative (-0.0 counts as negative) */
static int ar_eff_nonneg_finite( const double *eff, int clus )
{
	int j;
	for( j=0; j<clus; j++ )
		if( !isfinite( eff[j] ) || !( eff[j] >= 0.0 ) || signbit( eff[j] ) ) return( 0 );
	return( 1 );
}

/*
 * The site scores from the profile rows cp1 and cp2 (nu rows of len doubles each; row a holds bin
 * ub[a], and ub[] is descending):
 *
 *   stra[i] = ( sum of n_disFFT[ub[a]][ub[b]] * cp1[a][i] * cp2[b][i] ) / totaleff
 *
 * over the rows a of cp1 and b of cp2 that are nonzero in column i, with a in the outer loop.
 * The lists hat1 and hat2 of the original loop hold the nonzero bins in the same descending
 * order, so the same products are added in the same order.  A product is formed as
 * ( n * p1 ) * p2 and added with the rounding of MULADD, as the compiler does for the original
 * statement.  The vector loop does this for four columns at once and keeps the old sum in a
 * column where p1 or p2 is zero.
 *
 * A pair of bins with n_disFFT == 0 is left out when that cannot change a bit, that is without
 * fused multiply-adds and with finite, non-negative weights (eff_nonneg_finite): its product is
 * +0.0 then, and the sum, which starts at +0.0, is never -0.0.
 */
static void ar_stra( double *stra, const double *cp1, const double *cp2, int len, int nu, const int *ub,
                     double totaleff, int eff_nonneg_finite )
{
	int ra[26], nrb[26], rb[26][26], nra = 0, a, b, p, q, i = 0;
	double rw[26][26];
	int skip_zero = ( !MAFFT_CONTRACT_FMA && eff_nonneg_finite );

	for( a=0; a<nu; a++ )
	{
		int cnt = 0;
		for( b=0; b<nu; b++ )
		{
			int w = n_disFFT[ub[a]][ub[b]];
			if( skip_zero && w == 0 ) continue;
			rb[nra][cnt] = b;
			rw[nra][cnt] = (double)w;
			cnt++;
		}
		if( cnt > 0 )
		{
			ra[nra] = a;
			nrb[nra] = cnt;
			nra++;
		}
	}

#if defined(MAFFT_AVX2_PATHS)
	{
		const __m256d z = _mm256_setzero_pd(), vtot = _mm256_set1_pd( totaleff );
		for( ; i+4<=len; i+=4 )
		{
			__m256d acc = z;
			for( p=0; p<nra; p++ )
			{
				__m256d vp1 = _mm256_loadu_pd( cp1 + (size_t)ra[p]*len + i );
				__m256d nz1 = _mm256_cmp_pd( vp1, z, _CMP_NEQ_UQ );
				if( !_mm256_movemask_pd( nz1 ) ) continue;
				for( q=0; q<nrb[p]; q++ )
				{
					__m256d vp2 = _mm256_loadu_pd( cp2 + (size_t)rb[p][q]*len + i );
					__m256d nz = _mm256_and_pd( nz1, _mm256_cmp_pd( vp2, z, _CMP_NEQ_UQ ) );
					__m256d term = _mm256_mul_pd( _mm256_set1_pd( rw[p][q] ), vp1 );
					__m256d upd = VMULADD4( term, vp2, acc );
					acc = _mm256_blendv_pd( acc, upd, nz );
				}
			}
			_mm256_storeu_pd( stra + i, _mm256_div_pd( acc, vtot ) );
		}
	}
#endif
	for( ; i<len; i++ )
	{
		double acc = 0.0;
		for( p=0; p<nra; p++ )
		{
			double p1 = cp1[(size_t)ra[p]*len + i];
			if( !p1 ) continue;
			for( q=0; q<nrb[p]; q++ )
			{
				double p2 = cp2[(size_t)rb[p][q]*len + i];
				if( !p2 ) continue;
				acc = MULADD( rw[p][q] * p1, p2, acc );
			}
		}
		stra[i] = acc / totaleff;
	}
}

/* MAFFT_SELFCHECK: stra[] against the site score written as in the original loop. */
static void ar_stra_check( const double *stra, const double *cp1, const double *cp2, int len, int nu, const int *ub,
                           double totaleff )
{
	double *ref = malloc( sizeof( double ) * (size_t)( len + 1 ) );
	int i, a, b;

	if( !ref ) ErrorExit( "Cannot allocate memory." );
	for( i=0; i<len; i++ )
	{
		ref[i] = 0.0;
		for( a=0; a<nu; a++ )
		{
			double p1 = cp1[(size_t)a*len+i];
			if( !p1 ) continue;
			for( b=0; b<nu; b++ )
			{
				double p2 = cp2[(size_t)b*len+i];
				if( !p2 ) continue;
				ref[i] += n_disFFT[ub[a]][ub[b]] * p1 * p2;
			}
		}
		ref[i] /= totaleff;
		if( memcmp( &stra[i], &ref[i], sizeof( double ) ) )
			SELFCHECK_FAIL( "site score %d of %d: %.17g, expected %.17g", i, len, stra[i], ref[i] );
	}
	free( ref );
}

/*
 * Fills stra[0 .. len-1] with the site scores of alignableReagion() and returns 1.  Returns 0,
 * with stra[] untouched, when a character of the sequences has no bin in the alphabet or when
 * memory is short; the caller then runs the original loop.
 */
static int ar_stra_by_rows( double *stra, int clus1, int clus2, char **seq1, char **seq2, double *eff1, double *eff2,
                            int len, double totaleff )
{
	unsigned char seenc[0x100]; /* seenc[c] != 0: character c is counted as present */
	int used[26], ub[26], bin[26], cidx[0x100], nu = 0, c, i, j, k;
	unsigned char sdna5_loc[512], *sdna5 = NULL; /* sdna5[j] != 0: sequence j has only a, c, g, t and '-' */
	int sdna5_heap = 0;
	int accumulated = 0;
	int eff_nonneg_finite;
	double *cp1, *cp2;

	/* Which characters occur.  Marking a character whose bin is valid as present although it
	   does not occur only adds a row that stays zero, which ar_stra() skips. */
	memset( seenc, 0, sizeof( seenc ) );
#if defined(MAFFT_AVX2)
	if( amino_n['-'] >= 0 && amino_n['-'] < nalphabets &&
	    amino_n['a'] >= 0 && amino_n['a'] < nalphabets &&
	    amino_n['c'] >= 0 && amino_n['c'] < nalphabets &&
	    amino_n['g'] >= 0 && amino_n['g'] < nalphabets &&
	    amino_n['t'] >= 0 && amino_n['t'] < nalphabets )
	{
		seenc['-'] = seenc['a'] = seenc['c'] = seenc['g'] = seenc['t'] = 1;
		if( clus1 + clus2 <= (int)sizeof( sdna5_loc ) )
			sdna5 = sdna5_loc;
		else
		{
			sdna5 = malloc( (size_t)( clus1 + clus2 ) );
			sdna5_heap = ( sdna5 != NULL );
		}
		for( j=0; j<clus1+clus2; j++ )
		{
			unsigned char *s = (unsigned char *)( j < clus1 ? seq1[j] : seq2[j-clus1] );
			unsigned char d5 = 1;
			for( i=0; i+32<=len; i+=32 )
			{
				unsigned int m = ~ar_dna5_mask( _mm256_loadu_si256( (const __m256i *)( s + i ) ) );
				if( m )
				{
					d5 = 0;
					for( ; m; m &= m - 1 ) seenc[s[i + __builtin_ctz( m )]] = 1;
				}
			}
			for( ; i<len; i++ )
			{
				unsigned char ch = s[i];
				seenc[ch] = 1;
				if( ch != '-' && ch != 'a' && ch != 'c' && ch != 'g' && ch != 't' ) d5 = 0;
			}
			if( sdna5 ) sdna5[j] = d5;
		}
	}
	else
#endif
#if defined(MAFFT_BM_BYTES)
	{
		static const unsigned char common[] = "-acgtACGT";
		unsigned char cv[9];
		int nc = 0, q;
		for( q=0; common[q]; q++ )
			if( amino_n[common[q]] >= 0 && amino_n[common[q]] < nalphabets ) { seenc[common[q]] = 1; cv[nc++] = common[q]; }
		for( j=0; j<clus1+clus2; j++ )
		{
			unsigned char *s = (unsigned char *)( j < clus1 ? seq1[j] : seq2[j-clus1] );
			for( i=0; i+MAFFT_BM_BYTES<=len; i+=MAFFT_BM_BYTES )
			{
				unsigned long long m = ~mafft_bm_eqany( s + i, cv, nc ) & MAFFT_BM_ALL;
				for( ; m; m &= m - 1 ) seenc[s[i+MAFFT_BM_INDEX( m )]] = 1;
			}
			for( ; i<len; i++ ) seenc[s[i]] = 1;
		}
	}
#else
	for( j=0; j<clus1; j++ ) { unsigned char *s = (unsigned char *)seq1[j]; for( i=0; i<len; i++ ) seenc[s[i]] = 1; }
	for( j=0; j<clus2; j++ ) { unsigned char *s = (unsigned char *)seq2[j]; for( i=0; i<len; i++ ) seenc[s[i]] = 1; }
#endif

	/* The rows: the bins among 0 .. 25 that occur, in descending order as in hat1 and hat2 of the
	   original loop.  A bin from 26 on is not used by the site score.  cidx[c] is the row of
	   character c, or -1. */
	for( k=0; k<26; k++ ) used[k] = 0;
	for( c=0; c<0x100; c++ ) if( seenc[c] )
	{
		int b = amino_n[c];
		if( b < 0 || b >= nalphabets )
		{
			if( sdna5_heap ) free( sdna5 );
			return( 0 );
		}
		if( b < 26 ) used[b] = 1;
	}
	for( k=25; k>=0; k-- ) if( used[k] ) { bin[k] = nu; ub[nu++] = k; } else bin[k] = -1;
	for( c=0; c<0x100; c++ ) cidx[c] = ( seenc[c] && amino_n[c] < 26 ) ? bin[(int)amino_n[c]] : -1;

	if( ar_ccap < (size_t)len * nu * 2 + 1 )
	{
		free( ar_cprf );
		ar_ccap = (size_t)len * nu * 2 + 1;
		ar_cprf = malloc( sizeof( double ) * ar_ccap );
		if( ar_cprf == NULL )
		{
			ar_ccap = 0;
			if( sdna5_heap ) free( sdna5 );
			return( 0 );
		}
	}
	cp1 = ar_cprf;
	cp2 = ar_cprf + (size_t)len * nu;

	eff_nonneg_finite = ( ar_eff_nonneg_finite( eff1, clus1 ) && ar_eff_nonneg_finite( eff2, clus2 ) &&
	                      isfinite( totaleff ) );

#if defined(MAFFT_AVX2_PATHS)
	if( eff_nonneg_finite )
	{
		int b5[5], dna5_ok = 1, p, q;
		b5[0] = cidx['a']; b5[1] = cidx['c']; b5[2] = cidx['g']; b5[3] = cidx['t']; b5[4] = cidx['-'];
		for( k=0; k<5; k++ ) if( b5[k] < 0 ) dna5_ok = 0;
		for( p=0; p<5; p++ ) for( q=p+1; q<5; q++ ) if( b5[p] == b5[q] ) dna5_ok = 0;
		if( dna5_ok )
		{
			/* ar_accum_avx2() writes the five rows of b5[] completely; clear the others */
			for( k=0; k<nu; k++ )
			{
				if( k == b5[0] || k == b5[1] || k == b5[2] || k == b5[3] || k == b5[4] ) continue;
				memset( cp1 + (size_t)k * len, 0, sizeof( double ) * (size_t)len );
				memset( cp2 + (size_t)k * len, 0, sizeof( double ) * (size_t)len );
			}
			ar_accum_avx2( cp1, seq1, eff1, sdna5, clus1, len, cidx, b5 );
			ar_accum_avx2( cp2, seq2, eff2, sdna5 ? sdna5 + clus1 : NULL, clus2, len, cidx, b5 );
			accumulated = 1;
			if( MAFFT_SELFCHECK ) ar_accum_check( seq1, seq2, eff1, eff2, clus1, clus2, len, nu, cidx );
		}
	}
#endif
	if( sdna5_heap ) free( sdna5 );
	if( !accumulated )
	{
		memset( ar_cprf, 0, sizeof( double ) * (size_t)len * nu * 2 );
		for( j=0; j<clus1+clus2; j++ )
		{
			unsigned char *s = (unsigned char *)( j < clus1 ? seq1[j] : seq2[j-clus1] );
			double *cp = ( j < clus1 ) ? cp1 : cp2, e = ( j < clus1 ) ? eff1[j] : eff2[j-clus1];
			i = 0;
#if defined(MAFFT_BM_BYTES)
			for( ; i+MAFFT_BM_BYTES<=len; i+=MAFFT_BM_BYTES )
			{
				unsigned long long rest = MAFFT_BM_ALL;
				if( mafft_bm_eq( s + i, '-' ) == MAFFT_BM_ALL )
				{
					if( cidx['-'] >= 0 ) mafft_bm_addmask( cp + (size_t)cidx['-'] * len + i, MAFFT_BM_ALL, e );
					continue;
				}
#if defined(MAFFT_BM_PERCHAR)
				while( rest )
				{
					unsigned char c = s[i+MAFFT_BM_INDEX( rest )];
					unsigned long long m = mafft_bm_eq( s + i, c ) & rest;
					rest &= ~m;
					if( cidx[c] >= 0 ) mafft_bm_addmask( cp + (size_t)cidx[c] * len + i, m, e );
				}
#else
				{
					int q;
					(void)rest;
					for( q=i; q<i+MAFFT_BM_BYTES; q++ ) { int ci = cidx[s[q]]; if( ci >= 0 ) cp[(size_t)ci*len+q] += e; }
				}
#endif
			}
#endif
			for( ; i<len; i++ ) { int ci = cidx[s[i]]; if( ci >= 0 ) cp[(size_t)ci*len+i] += e; }
		}
	}

	/* Leave the rows for partA__align(), which copies its profiles from them when Falign_localhom()
	   has armed mafft_ar_cache. */
	if( nalphabets <= 26 )
	{
		mafft_ar_cache.valid = 1;
		mafft_ar_cache.len = len;
		mafft_ar_cache.nu = nu;
		mafft_ar_cache.clus1 = clus1;
		mafft_ar_cache.clus2 = clus2;
		mafft_ar_cache.nalph = nalphabets;
		mafft_ar_cache.generation = constants_generation;
		for( k=0; k<nu; k++ ) mafft_ar_cache.ub[k] = ub[k];
		mafft_ar_cache.cp1 = cp1;
		mafft_ar_cache.cp2 = cp2;
		mafft_ar_cache.eff1 = eff1;
		mafft_ar_cache.eff2 = eff2;
	}

	ar_stra( stra, cp1, cp2, len, nu, ub, totaleff, eff_nonneg_finite );
	if( MAFFT_SELFCHECK ) ar_stra_check( stra, cp1, cp2, len, nu, ub, totaleff );
	return( 1 );
}

int alignableReagion( int    clus1, int    clus2, 
					   char  **seq1, char  **seq2,
					   double *eff1, double *eff2,
					   Segment *seg )
{
	int i, j, k;
	int status, starttmp = 0; // by D.Mathog, a gess
	double score;
	int value = 0;
	int len, maxlen;
	int length = 0; // by D.Mathog, a gess
	static TLS double *stra = NULL;
	static TLS int alloclen = 0;
	double totaleff;
	double cumscore;
	static TLS double threshold;
	static TLS double *prf1 = NULL;
	static TLS double *prf2 = NULL;
	static TLS int *hat1 = NULL;
	static TLS int *hat2 = NULL;
	int pre1, pre2;
#if 0
	char **seq1pt;
	char **seq2pt;
	double *eff1pt;
	double *eff2pt;
#endif

#if 0
	fprintf( stderr, "### In alignableRegion, clus1=%d, clus2=%d \n", clus1, clus2 );
	fprintf( stderr, "seq1[0] = %s\n", seq1[0] );
	fprintf( stderr, "seq2[0] = %s\n", seq2[0] );
	fprintf( stderr, "eff1[0] = %f\n", eff1[0] );
	fprintf( stderr, "eff2[0] = %f\n", eff2[0] );
#endif

	if( clus1 == 0 )
	{
		if( stra ) FreeDoubleVec( stra ); stra = NULL;
		if( prf1 ) FreeDoubleVec( prf1 ); prf1 = NULL;
		if( prf2 ) FreeDoubleVec( prf2 ); prf2 = NULL;
		if( hat1 ) FreeIntVec( hat1 ); hat1 = NULL;
		if( hat2 ) FreeIntVec( hat2 ); hat2 = NULL;
		free( ar_cprf ); ar_cprf = NULL; ar_ccap = 0;
		memset( &mafft_ar_cache, 0, sizeof( mafft_ar_cache ) );
		alloclen = 0;
		return( 0 );
	}
	mafft_ar_cache.valid = 0; /* until ar_stra_by_rows() has filled the profile rows again */

	if( prf1 == NULL )
	{
		prf1 = AllocateDoubleVec( nalphabets );
		prf2 = AllocateDoubleVec( nalphabets );
		hat1 = AllocateIntVec( nalphabets+1 );
		hat2 = AllocateIntVec( nalphabets+1 );
	}

	len = MIN( strlen( seq1[0] ), strlen( seq2[0] ) );
	maxlen = MAX( strlen( seq1[0] ), strlen( seq2[0] ) ) + fftWinSize;
	if( alloclen < maxlen )
	{
		if( alloclen )
		{
			FreeDoubleVec( stra );
		}
		else
		{
			threshold = (int)fftThreshold / 100.0 * 600.0 * fftWinSize;
		}
		stra = AllocateDoubleVec( maxlen );
		alloclen = maxlen;
	}


	totaleff = 0.0;
	for( i=0; i<clus1; i++ ) for( j=0; j<clus2; j++ ) totaleff += eff1[i] * eff2[j];
	if( ar_stra_by_rows( stra, clus1, clus2, seq1, seq2, eff1, eff2, len, totaleff ) ) goto sitescoredone;
	for( i=0; i<len; i++ )
	{
		/* make prfs */
		for( j=0; j<nalphabets; j++ )
		{
			prf1[j] = 0.0;
			prf2[j] = 0.0;
		}
#if 0
		seq1pt = seq1;
		eff1pt = eff1;
		j = clus1;
		while( j-- ) prf1[amino_n[(*seq1pt++)[i]]] += *eff1pt++;
#else
		for( j=0; j<clus1; j++ ) prf1[amino_n[(unsigned char)seq1[j][i]]] += eff1[j];
#endif
		for( j=0; j<clus2; j++ ) prf2[amino_n[(unsigned char)seq2[j][i]]] += eff2[j];

		/* make hats */
		pre1 = pre2 = nalphabets;
		for( j=25; j>=0; j-- )
		{
			if( prf1[j] )
			{
				hat1[pre1] = j;
				pre1 = j;
			}
			if( prf2[j] )
			{
				hat2[pre2] = j;
				pre2 = j;
			}
		}
		hat1[pre1] = -1;
		hat2[pre2] = -1;

		/* make site score */
		stra[i] = 0.0;
		for( k=hat1[nalphabets]; k!=-1; k=hat1[k] ) 
			for( j=hat2[nalphabets]; j!=-1; j=hat2[j] ) 
//				stra[i] += n_dis[k][j] * prf1[k] * prf2[j];
				stra[i] += n_disFFT[k][j] * prf1[k] * prf2[j];
		stra[i] /= totaleff;
	}

sitescoredone:
	(seg+0)->skipForeward = 0;
	(seg+1)->skipBackward = 0;
	status = 0;
	cumscore = 0.0;
	score = 0.0;
	for( j=0; j<fftWinSize; j++ ) score += stra[j];

	for( i=1; i<len-fftWinSize; i++ )
	{
		score = score - stra[i-1] + stra[i+fftWinSize-1];
#if TMPTMPTMP
		fprintf( stderr, "%d %10.0f   ? %10.0f\n", i, score, threshold );
#endif

		if( score > threshold )
		{
#if 0
			seg->start = i;
			seg->end = i;
			seg->center = ( seg->start + seg->end + fftWinSize ) / 2 ;
			seg->score = score;
			status = 0;
			value++;
#else
			if( !status )
			{
				status = 1;
				starttmp = i;
				length = 0;
				cumscore = 0.0;
			}
			length++;
			cumscore += score;
#endif
		}
		if( score <= threshold || length > SEGMENTSIZE )
		{
			if( status )
			{
				if( length > fftWinSize )
				{
					seg->start = starttmp;
					seg->end = i;
					seg->center = ( seg->start + seg->end + fftWinSize ) / 2 ;
					seg->score = cumscore;
#if 0
					fprintf( stderr, "%d-%d length = %d, score = %f, value = %d\n", seg->start, seg->end, length, cumscore, value );
#endif
					if( length > SEGMENTSIZE )
					{
						(seg+0)->skipForeward = 1;
						(seg+1)->skipBackward = 1;
					}
					else
					{
						(seg+0)->skipForeward = 0;
						(seg+1)->skipBackward = 0;
					}
					value++;
					seg++;
				}
				length = 0;
				cumscore = 0.0;
				status = 0;
				starttmp = i;
				if( value > MAXSEG - 3 ) ErrorExit( "TOO MANY SEGMENTS!");
			}
		}
	}
	if( status && length > fftWinSize )
	{
		seg->end = i;
		seg->start = starttmp;
		seg->center = ( starttmp + i + fftWinSize ) / 2 ;
		seg->score = cumscore;
#if 0
fprintf( stderr, "%d-%d length = %d\n", seg->start, seg->end, length );
#endif
		value++;
	}
#if TMPTMPTMP
	exit( 0 );
#endif
//	fprintf( stderr, "returning %d\n", value );
	return( value );
}


static int permit( Segment *seg1, Segment *seg2 )
{
	return( 0 );
	if( seg1->end >= seg2->start ) return( 0 );
	if( seg1->pair->end >= seg2->pair->start ) return( 0 );
	else return( 1 );
}

void blockAlign2( int *cut1, int *cut2, Segment **seg1, Segment **seg2, double **ocrossscore, int *ncut )
{
	int i, j, k, shift, cur1, cur2, count, klim;
	static TLS int crossscoresize = 0;
	static TLS int *result1 = NULL;
	static TLS int *result2 = NULL;
	static TLS int *ocut1 = NULL;
	static TLS int *ocut2 = NULL;
	double maximum;
	static TLS double **crossscore = NULL;
	static TLS int **track = NULL;
	static TLS double maxj, maxi;
	static TLS int pointj, pointi;

	if( cut1 == NULL) 
	{
		if( result1 )
		{
			if( result1 ) free( result1 ); result1 = NULL;
			if( result2 ) free( result2 ); result2 = NULL;
			if( ocut1 ) free( ocut1 ); ocut1 = NULL;
			if( ocut2 ) free( ocut2 ); ocut2 = NULL;
			if( track ) FreeIntMtx( track ); track = NULL;
	        	if( crossscore ) FreeDoubleMtx( crossscore ); crossscore = NULL;
		}
		crossscoresize = 0;
		return;
	}

	if( result1 == NULL )
	{
		result1 = AllocateIntVec( MAXSEG );
		result2 = AllocateIntVec( MAXSEG );
		ocut1 = AllocateIntVec( MAXSEG );
		ocut2 = AllocateIntVec( MAXSEG );
	}

    if( crossscoresize < *ncut+2 )
    {
        crossscoresize = *ncut+2;
		if( fftkeika ) fprintf( stderr, "allocating crossscore and track, size = %d\n", crossscoresize );
		if( track ) FreeIntMtx( track );
        if( crossscore ) FreeDoubleMtx( crossscore );
		track = AllocateIntMtx( crossscoresize, crossscoresize );
        crossscore = AllocateDoubleMtx( crossscoresize, crossscoresize );
    }

#if 0
	for( i=0; i<*ncut-2; i++ )
		fprintf( stderr, "%d.start = %d, score = %f\n", i, seg1[i]->start, seg1[i]->score );

	for( i=0; i<*ncut; i++ )
		fprintf( stderr, "i=%d, cut1 = %d, cut2 = %d\n", i, cut1[i], cut2[i] );
	for( i=0; i<*ncut; i++ ) 
	{
		for( j=0; j<*ncut; j++ )
			fprintf( stderr, "%#4.0f ", ocrossscore[i][j] );
		fprintf( stderr, "\n" );
	}
#endif

	for( i=0; i<*ncut; i++ ) for( j=0; j<*ncut; j++ )  /* mudadanaa */
		crossscore[i][j] = ocrossscore[i][j];
	for( i=0; i<*ncut; i++ ) 
	{
		ocut1[i] = cut1[i];
		ocut2[i] = cut2[i];
	}

	for( i=1; i<*ncut; i++ )
	{
#if 0
		fprintf( stderr, "### i=%d/%d\n", i,*ncut );
#endif
		for( j=1; j<*ncut; j++ )
		{
			pointi = 0; maxi = 0.0;
			klim = j-2;
			for( k=0; k<klim; k++ )
			{
/*
				fprintf( stderr, "k=%d, i=%d\n", k, i );
*/
				if( k && k<*ncut-1 && j<*ncut-1 && !permit( seg1[k-1], seg1[j-1] ) ) continue;
				if( crossscore[i-1][k] > maxj )
				{
					pointi = k;
					maxi = crossscore[i-1][k];
				}
			}

			pointj = 0; maxj = 0.0;
			klim = i-2;
			for( k=0; k<klim; k++ )
			{
				if( k && k<*ncut-1 && i<*ncut-1 && !permit( seg2[k-1], seg2[i-1] ) ) continue;
				if( crossscore[k][j-1] > maxj )
				{
					pointj = k;
					maxj = crossscore[k][j-1];
				}
			}	

			maxi += penalty;
			maxj += penalty;

			maximum = crossscore[i-1][j-1];
			track[i][j] = 0;

			if( maximum < maxi )
			{
				maximum = maxi ;
				track[i][j] = j - pointi;
			}

			if( maximum < maxj )
			{
				maximum = maxj ;
				track[i][j] = pointj - i;
			}

			crossscore[i][j] += maximum;
		}
	}
#if 0
	for( i=0; i<*ncut; i++ ) 
	{
		for( j=0; j<*ncut; j++ )
			fprintf( stderr, "%3d ", track[i][j] );
		fprintf( stderr, "\n" );
	}
#endif


	result1[MAXSEG-1] = *ncut-1;
	result2[MAXSEG-1] = *ncut-1;

	for( i=MAXSEG-1; i>=1; i-- )
	{
		cur1 = result1[i];
		cur2 = result2[i];
		if( cur1 == 0 || cur2 == 0 ) break;
		shift = track[cur1][cur2];
		if( shift == 0 )
		{
			result1[i-1] = cur1 - 1;
			result2[i-1] = cur2 - 1;
			continue;
		}
		else if( shift > 0 )
		{
			result1[i-1] = cur1 - 1;
			result2[i-1] = cur2 - shift;
		}
		else if( shift < 0 )
		{
			result1[i-1] = cur1 + shift;
			result2[i-1] = cur2 - 1;
		}
	}

	count = 0;
	for( j=i; j<MAXSEG; j++ )
	{
		if( ocrossscore[result1[j]][result2[j]] == 0.0 ) continue;

		if( result1[j] == result1[j-1] || result2[j] == result2[j-1] )
			if( ocrossscore[result1[j]][result2[j]] > ocrossscore[result1[j-1]][result2[j-1]] )
				count--;
				
		cut1[count] = ocut1[result1[j]];
		cut2[count] = ocut2[result2[j]];

		count++;
	}

	*ncut = count;
#if 0
	for( i=0; i<*ncut; i++ )
		fprintf( stderr, "i=%d, cut1 = %d, cut2 = %d\n", i, cut1[i], cut2[i] );
#endif
}

void blockAlign3( int *cut1, int *cut2, Segment **seg1, Segment **seg2, double **ocrossscore, int *ncut )
// memory complexity = O(n^3), time complexity = O(n^2)
{
	int i, j, shift, cur1, cur2, count;
	static TLS int crossscoresize = 0;
	static TLS int jumpposi, *jumppos;
	static TLS double jumpscorei, *jumpscore;
	static TLS int *result1 = NULL;
	static TLS int *result2 = NULL;
	static TLS int *ocut1 = NULL;
	static TLS int *ocut2 = NULL;
	double maximum;
	static TLS double **crossscore = NULL;
	static TLS int **track = NULL;

	if( result1 == NULL )
	{
		result1 = AllocateIntVec( MAXSEG );
		result2 = AllocateIntVec( MAXSEG );
		ocut1 = AllocateIntVec( MAXSEG );
		ocut2 = AllocateIntVec( MAXSEG );
	}
    if( crossscoresize < *ncut+2 )
    {
        crossscoresize = *ncut+2;
		if( fftkeika ) fprintf( stderr, "allocating crossscore and track, size = %d\n", crossscoresize );
		if( track ) FreeIntMtx( track );
        if( crossscore ) FreeDoubleMtx( crossscore );
        if( jumppos ) FreeIntVec( jumppos );
        if( jumpscore ) FreeDoubleVec( jumpscore );
		track = AllocateIntMtx( crossscoresize, crossscoresize );
        crossscore = AllocateDoubleMtx( crossscoresize, crossscoresize );
        jumppos = AllocateIntVec( crossscoresize );
        jumpscore = AllocateDoubleVec( crossscoresize );
    }

#if 0
	for( i=0; i<*ncut-2; i++ )
		fprintf( stderr, "%d.start = %d, score = %f\n", i, seg1[i]->start, seg1[i]->score );

	for( i=0; i<*ncut; i++ )
		fprintf( stderr, "i=%d, cut1 = %d, cut2 = %d\n", i, cut1[i], cut2[i] );
	for( i=0; i<*ncut; i++ ) 
	{
		for( j=0; j<*ncut; j++ )
			fprintf( stderr, "%#4.0f ", ocrossscore[i][j] );
		fprintf( stderr, "\n" );
	}
#endif

	for( i=0; i<*ncut; i++ ) for( j=0; j<*ncut; j++ )  /* mudadanaa */
		crossscore[i][j] = ocrossscore[i][j];
	for( i=0; i<*ncut; i++ ) 
	{
		ocut1[i] = cut1[i];
		ocut2[i] = cut2[i];
	}
	for( j=0; j<*ncut; j++ )
	{
		jumpscore[j] = -999.999;
		jumppos[j] = -1;
	}

	for( i=1; i<*ncut; i++ )
	{

		jumpscorei = -999.999;
		jumpposi = -1;

		for( j=1; j<*ncut; j++ )
		{
#if 1
			fprintf( stderr, "in blockalign3, ### i=%d, j=%d\n", i, j );
#endif


#if 0
			for( k=0; k<j-2; k++ )
			{
/*
				fprintf( stderr, "k=%d, i=%d\n", k, i );
*/
				if( k && k<*ncut-1 && j<*ncut-1 && !permit( seg1[k-1], seg1[j-1] ) ) continue;
				if( crossscore[i-1][k] > maxj )
				{
					pointi = k;
					maxi = crossscore[i-1][k];
				}
			}

			pointj = 0; maxj = 0.0;
			for( k=0; k<i-2; k++ )
			{
				if( k && k<*ncut-1 && i<*ncut-1 && !permit( seg2[k-1], seg2[i-1] ) ) continue;
				if( crossscore[k][j-1] > maxj )
				{
					pointj = k;
					maxj = crossscore[k][j-1];
				}
			}	


			maxi += penalty;
			maxj += penalty;
#endif
			maximum = crossscore[i-1][j-1];
			track[i][j] = 0;

			if( maximum < jumpscorei && permit( seg1[jumpposi], seg1[i] ) )
			{
				maximum = jumpscorei;
				track[i][j] = j - jumpposi;
			}

			if( maximum < jumpscore[j] && permit( seg2[jumppos[j]], seg2[j] ) )
			{
				maximum = jumpscore[j];
				track[i][j] = jumpscore[j] - i;
			}

			crossscore[i][j] += maximum;

			if( jumpscorei < crossscore[i-1][j] )
			{
				jumpscorei = crossscore[i-1][j];
				jumpposi = j;
			}

			if( jumpscore[j] < crossscore[i][j-1] )
			{
				jumpscore[j] = crossscore[i][j-1];
				jumppos[j] = i;
			}
		}
	}
#if 0
	for( i=0; i<*ncut; i++ ) 
	{
		for( j=0; j<*ncut; j++ )
			fprintf( stderr, "%3d ", track[i][j] );
		fprintf( stderr, "\n" );
	}
#endif


	result1[MAXSEG-1] = *ncut-1;
	result2[MAXSEG-1] = *ncut-1;

	for( i=MAXSEG-1; i>=1; i-- )
	{
		cur1 = result1[i];
		cur2 = result2[i];
		if( cur1 == 0 || cur2 == 0 ) break;
		shift = track[cur1][cur2];
		if( shift == 0 )
		{
			result1[i-1] = cur1 - 1;
			result2[i-1] = cur2 - 1;
			continue;
		}
		else if( shift > 0 )
		{
			result1[i-1] = cur1 - 1;
			result2[i-1] = cur2 - shift;
		}
		else if( shift < 0 )
		{
			result1[i-1] = cur1 + shift;
			result2[i-1] = cur2 - 1;
		}
	}

	count = 0;
	for( j=i; j<MAXSEG; j++ )
	{
		if( ocrossscore[result1[j]][result2[j]] == 0.0 ) continue;

		if( result1[j] == result1[j-1] || result2[j] == result2[j-1] )
			if( ocrossscore[result1[j]][result2[j]] > ocrossscore[result1[j-1]][result2[j-1]] )
				count--;
				
		cut1[count] = ocut1[result1[j]];
		cut2[count] = ocut2[result2[j]];

		count++;
	}

	*ncut = count;
#if 0
	for( i=0; i<*ncut; i++ )
		fprintf( stderr, "i=%d, cut1 = %d, cut2 = %d\n", i, cut1[i], cut2[i] );
#endif
}


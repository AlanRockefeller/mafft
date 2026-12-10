#include "mltaln.h"
#include "dp.h"

#define MACHIGAI 0
#define OUTGAP0TRY 1
#define DEBUG 0
#define XXXXXXX    0
#define USE_PENALTY_EX  0
#define FASTMATCHCALC 1

#if 0
static void st_OpeningGapCount( double *ogcp, int clus, char **seq, double *eff, int len )
{
	int i, j, gc, gb; 
	double feff;
	
	for( i=0; i<len; i++ ) ogcp[i] = 0.0;
	for( j=0; j<clus; j++ ) 
	{
		feff = (double)eff[j];
		gc = 0;
		for( i=0; i<len; i++ ) 
		{
			gb = gc;
			gc = ( seq[j][i] == '-' );
			{
				if( !gb *  gc ) ogcp[i] += feff;
			}
		}
	}
}

static void st_FinalGapCount( double *fgcp, int clus, char **seq, double *eff, int len )
{
	int i, j, gc, gb; 
	double feff;
	
	for( i=0; i<len; i++ ) fgcp[i] = 0.0;
	for( j=0; j<clus; j++ ) 
	{
		feff = (double)eff[j];
		gc = ( seq[j][0] == '-' );
		for( i=1; i<len+1; i++ ) 
		{
			gb = gc;
			gc = ( seq[j][i] == '-' );
			{
				if( gb * !gc ) fgcp[i-1] += feff;
			}
		}
	}
}
#endif


			
		

static TLS int impalloclen = 0;
static TLS double **impmtx = NULL;
double part_imp_match_out_sc( int i1, int j1 )
{
//	fprintf( stderr, "impalloclen = %d\n", impalloclen );
//	fprintf( stderr, "i1,j1=%d,%d -> impmtx=%f\n", i1, j1, impmtx[i1][j1] );
	return( impmtx[i1][j1] );
#if 0
	if( i1 == l1 || j1 == l2 ) return( 0.0 );
	return( impmtx[i1+start1][j1+start2] );
#endif
}
static void part_imp_match_out_vead_gapmap( double *imp, int i1, int lgth2, int start2, int *gapmap2 )
{
#if FASTMACHCALC
	double *pt = imp;
	int *gapmappt = gapmap2;
	while( lgth2-- )
		*pt++ += impmtx[i1][start2+*gapmappt++];
#else
	int j;
	for( j=0; j<lgth2; j++ )
	{
		imp[j] += impmtx[i1][start2+gapmap2[j]];
	}
#endif
}

static void part_imp_match_out_vead_tate_gapmap( double *imp, int j1, int lgth1, int start1, int *gapmap1 )
{
#if FASTMACHCALC
	double *pt = imp;
	int *gapmappt = gapmap1;
	while( lgth1-- )
		*pt++ = impmtx[start1+*gapmappt++][j1];
#else
	int i;
	for( i=0; i<lgth1; i++ )
	{
		imp[i] += impmtx[start1+gapmap1[i]][j1];
	}
#endif
}

/*
 * The importance matrix of this file (impmtx).
 *
 * It is one block from AllocateFloatMtxBlock(): the walk of fillimp_track() touches a different
 * row at every step.  Only the layout differs from AllocateFloatMtx().
 *
 * While impclean is 1, row i is +0.0 outside the columns improwlo[i] .. improwhi[i]: imp_clear()
 * zeroes the matrix and fillimp_track() reports the range of columns it wrote in each row.
 * part_imp_match_out_vead_gapmap_fast() uses this to skip the cells that would only add 0.0, and
 * the next imp_clear() to zero only those ranges instead of lgth1 x lgth2 cells.
 */
static TLS int *improwlo = NULL, *improwhi = NULL;
static TLS int impclean = 0;

static double **imp_alloc( int n )
{
	double **m = AllocateFloatMtxBlock( n );

	improwlo = malloc( sizeof( int ) * n );
	improwhi = malloc( sizeof( int ) * n );
	if( !improwlo || !improwhi ) ErrorExit( "Cannot allocate the importance matrix." );
	impclean = 0;
	return( m );
}

static void imp_free( double **m )
{
	FreeFloatMtxBlock( m );
	free( improwlo );
	free( improwhi );
	improwlo = improwhi = NULL;
	impclean = 0;
}

/* impmtx = 0.0 (all n x n cells the first time, later only the ranges that were written) */
static void imp_clear( double **m, int n )
{
	int i, j;
	if( !impclean )
	{
		for( i=0; i<n; i++ ) for( j=0; j<n; j++ ) m[i][j] = 0.0;
	}
	else
	{
		for( i=0; i<n; i++ ) for( j=improwlo[i]; j<=improwhi[i]; j++ ) m[i][j] = 0.0;
	}
	for( i=0; i<n; i++ )
	{
		improwlo[i] = n;
		improwhi[i] = -1;
	}
	impclean = 1;
}

/* imp[j] += src[j] for a <= j < b */
static inline void imp_add_contig( double *imp, const double *src, int a, int b )
{
	int j = a;
#if defined(MAFFT_AVX512)
	for( ; j+8<=b; j+=8 )
		_mm512_storeu_pd( imp + j, _mm512_add_pd( _mm512_loadu_pd( imp + j ), _mm512_loadu_pd( src + j ) ) );
#elif defined(MAFFT_AVX2)
	for( ; j+4<=b; j+=4 )
		_mm256_storeu_pd( imp + j, _mm256_add_pd( _mm256_loadu_pd( imp + j ), _mm256_loadu_pd( src + j ) ) );
#elif defined(MAFFT_A64)
	for( ; j+2<=b; j+=2 )
		vst1q_f64( imp + j, vaddq_f64( vld1q_f64( imp + j ), vld1q_f64( src + j ) ) );
#endif
	for( ; j<b; j++ ) imp[j] += src[j];
}

/* imp[j] += row[gapmap2[j]] for a <= j < b: one add per element, as in the original loop.  Where
   4 consecutive j map to 4 consecutive columns the AVX2 and NEON loops load them as vectors. */
static inline void imp_add_gather( double *imp, const double *row, const int *gapmap2, int a, int b )
{
	int j = a;
#if defined(MAFFT_AVX512)
	for( ; j+8<=b; j+=8 )
	{
		__m512d g = _mm512_i32gather_pd( _mm256_loadu_si256( (__m256i *)( gapmap2 + j ) ), row, 8 );
		_mm512_storeu_pd( imp + j, _mm512_add_pd( _mm512_loadu_pd( imp + j ), g ) );
	}
#elif defined(MAFFT_AVX2)
	/* Where gapmap2 maps 4 consecutive j to 4 consecutive columns, one vector load of the row;
	   otherwise an AVX2 gather.  The same single add for every element. */
	{
		const __m128i step = _mm_setr_epi32( 0, 1, 2, 3 );
		for( ; j+4<=b; j+=4 )
		{
			__m128i idx = _mm_loadu_si128( (const __m128i *)( gapmap2 + j ) );
			int g0 = gapmap2[j];
			__m256d g;
			if( _mm_movemask_epi8( _mm_cmpeq_epi32( idx, _mm_add_epi32( _mm_set1_epi32( g0 ), step ) ) ) == 0xffff )
				g = _mm256_loadu_pd( row + g0 );
			else
				g = _mm256_i32gather_pd( row, idx, 8 );
			_mm256_storeu_pd( imp + j, _mm256_add_pd( _mm256_loadu_pd( imp + j ), g ) );
		}
	}
#elif defined(MAFFT_A64)
	/* No gather on NEON: where gapmap2 maps 4 consecutive j to 4 consecutive columns (most of the
	   time), two vector loads; otherwise the scalar adds.  The same add for every element. */
	{
		const int32x4_t step = { 0, 1, 2, 3 };
		for( ; j+4<=b; j+=4 )
		{
			int g0 = gapmap2[j];
			if( vminvq_u32( vceqq_s32( vld1q_s32( gapmap2 + j ), vaddq_s32( vdupq_n_s32( g0 ), step ) ) ) )
			{
				vst1q_f64( imp + j, vaddq_f64( vld1q_f64( imp + j ), vld1q_f64( row + g0 ) ) );
				vst1q_f64( imp + j + 2, vaddq_f64( vld1q_f64( imp + j + 2 ), vld1q_f64( row + g0 + 2 ) ) );
			}
			else
			{
				imp[j] += row[gapmap2[j]]; imp[j+1] += row[gapmap2[j+1]];
				imp[j+2] += row[gapmap2[j+2]]; imp[j+3] += row[gapmap2[j+3]];
			}
		}
	}
#endif
	for( ; j<b; j++ ) imp[j] += row[gapmap2[j]];
}

/*
 * imp[j] += 0.0 for a <= j < b: what the original loop does to a cell whose impmtx value is +0.0.
 * It changes imp[j] only if imp[j] is -0.0.  The match scores that imp[] holds on entry are sums
 * that start from +0.0; they can be -0.0 only in a build that fuses a*b+c (a first product that
 * underflows), so the other builds skip these additions.
 */
static inline void imp_add_zero( double *imp, int a, int b )
{
#if MAFFT_CONTRACT_FMA
	int j;
	for( j=a; j<b; j++ ) imp[j] += 0.0;
#else
	(void)imp; (void)a; (void)b;
#endif
}

/*
 * part_imp_match_out_vead_gapmap() for the matrix described above.  The columns
 * start2+gapmap2[j] increase with j, so only one stretch [a, b) of j reads the stored range of
 * row i1; every other imp[j] would receive + 0.0 (imp_add_zero).  Inside the stretch every
 * element receives the same single addition as in the original loop.
 */
static void part_imp_match_out_vead_gapmap_fast( double *imp, int i1, int lgth2, int start2, int *gapmap2 )
{
	double *row = impmtx[i1] + start2;
	double *ref = NULL;

	if( lgth2 <= 0 ) return;
	if( MAFFT_SELFCHECK )
	{
		ref = AllocateDoubleVec( lgth2 );
		memcpy( ref, imp, sizeof( double ) * (size_t)lgth2 );
	}
	if( !impclean )
	{
		imp_add_gather( imp, row, gapmap2, 0, lgth2 );
	}
	else
	{
		int lo = improwlo[i1] - start2, hi = improwhi[i1] - start2;
		int g0 = gapmap2[0], glast = gapmap2[lgth2 - 1];
		int a, b;
		if( hi < g0 || lo > glast || lo > hi )
		{
			/* the stored range of the row is not read at all */
			imp_add_zero( imp, 0, lgth2 );
		}
		else if( glast - g0 == lgth2 - 1 )
		{
			/* gapmap2[] increases strictly, so here gapmap2[j] == g0 + j for every j */
			int l = lo - g0, h = hi - g0;
			a = ( l < 0 ) ? 0 : l;
			b = ( h + 1 > lgth2 ) ? lgth2 : ( h + 1 );
			imp_add_zero( imp, 0, a );
			imp_add_zero( imp, b, lgth2 );
			imp_add_contig( imp, row + g0, a, b );
		}
		else
		{
			/* binary searches: a = first j with gapmap2[j] >= lo, b = first j with gapmap2[j] > hi */
			int l = 0, r = lgth2;
			while( l < r )
			{
				int m = ( l + r ) >> 1;
				int lt = ( gapmap2[m] < lo );
				l = lt ? m + 1 : l;
				r = lt ? r : m;
			}
			a = l;
			l = a; r = lgth2;
			while( l < r )
			{
				int m = ( l + r ) >> 1;
				int le = ( gapmap2[m] <= hi );
				l = le ? m + 1 : l;
				r = le ? r : m;
			}
			b = l;
			imp_add_zero( imp, 0, a );
			imp_add_zero( imp, b, lgth2 );
			if( b <= a )
				;
			else if( gapmap2[b - 1] - gapmap2[a] == b - a - 1 )
				imp_add_contig( imp, row + ( gapmap2[a] - a ), a, b );
			else
				imp_add_gather( imp, row, gapmap2, a, b );
		}
	}
	if( MAFFT_SELFCHECK )
	{
		part_imp_match_out_vead_gapmap( ref, i1, lgth2, start2, gapmap2 );
		if( memcmp( imp, ref, sizeof( double ) * (size_t)lgth2 ) )
			SELFCHECK_FAIL( "row i1=%d start2=%d lgth2=%d differs from part_imp_match_out_vead_gapmap", i1, start2, lgth2 );
		free( ref );
	}
}

#if 1
void part_imp_match_init_strict( double *imp, int clus1, int clus2, int lgth1, int lgth2, char **seq1, char **seq2, double *eff1, double *eff2, double *eff1_kozo, double *eff2_kozo, LocalHom ***localhom, char *swaplist, int forscore, int *orinum1, int *orinum2 )
{
//	int i, j, k1, k2, tmpint, start1, start2, end1, end2;
//	double effij;
//	double effij_kozo;
//	double effijx;
//	char *pt, *pt1, *pt2;
//	static TLS char *nocount1 = NULL;
//	static TLS char *nocount2 = NULL;
//	LocalHom *tmpptr;

	if( seq1 == NULL )
	{
		if( impmtx ) imp_free( impmtx );
		fillimp_diag_free();
		impmtx = NULL;
//		if( nocount1 ) free( nocount1 );
//		nocount1 = NULL;
//		if( nocount2 ) free( nocount2 );
//		nocount2 = NULL;
		
		return;
	}

	if( impalloclen < lgth1 + 2 || impalloclen < lgth2 + 2 )
	{
		if( impmtx ) imp_free( impmtx );
//		if( nocount1 ) free( nocount1 );
//		if( nocount2 ) free( nocount2 );
		impalloclen = MAX( lgth1, lgth2 ) + 2;
		impmtx = imp_alloc( impalloclen );
//		nocount1 = AllocateCharVec( impalloclen );
//		nocount2 = AllocateCharVec( impalloclen );
	}

	imp_clear( impmtx, impalloclen );
	fillimp_track( impmtx, imp, clus1, clus2, lgth1, lgth2, seq1, seq2, eff1, eff2, eff1_kozo, eff2_kozo, localhom, swaplist, forscore, orinum1, orinum2, improwlo, improwhi );
}
#else
#endif


void part_imp_rna( int nseq1, int nseq2, char **seq1, char **seq2, double *eff1, double *eff2, RNApair ***grouprna1, RNApair ***grouprna2, int *gapmap1, int *gapmap2, RNApair *additionalpair )
{
	foldrna( nseq1, nseq2, seq1, seq2, eff1, eff2, grouprna1, grouprna2, impmtx, gapmap1, gapmap2, additionalpair );
	impclean = 0; /* foldrna writes outside the tracked ranges */
}




static void match_calc( double *match, double **cpmx1, double **cpmx2, int i1, int lgth2, double **doublework, int **intwork, int initialize )
{
#if FASTMATCHCALC
	int j, l;
//	double scarr[26];
	double **cpmxpd = doublework;
	int **cpmxpdn = intwork;
	double *matchpt, *cpmxpdpt, **cpmxpdptpt;
	int *cpmxpdnpt, **cpmxpdnptpt;
	double *scarr;
	scarr = calloc( nalphabets, sizeof( double ) );
	if( initialize )
	{
		int count = 0;
		for( j=0; j<lgth2; j++ )
		{
			count = 0;
			for( l=0; l<nalphabets; l++ )
			{
				if( cpmx2[l][j] )
				{
					cpmxpd[j][count] = cpmx2[l][j];
					cpmxpdn[j][count] = l;
					count++;
				}
			}
			cpmxpdn[j][count] = -1;
		}
	}

	{
		for( l=0; l<nalphabets; l++ )
		{
			scarr[l] = 0.0;
			for( j=0; j<nalphabets; j++ )
				scarr[l] += n_dis_consweight_multi[j][l] * cpmx1[j][i1];
//				scarr[l] += n_dis[j][l] * cpmx1[j][i1];
		}
		matchpt = match;
		cpmxpdnptpt = cpmxpdn;
		cpmxpdptpt = cpmxpd;
		while( lgth2-- )
		{
			*matchpt = 0.0;
			cpmxpdnpt = *cpmxpdnptpt++;
			cpmxpdpt = *cpmxpdptpt++;
			while( *cpmxpdnpt>-1 )
				*matchpt += scarr[*cpmxpdnpt++] * *cpmxpdpt++;
			matchpt++;
		} 
	}
	free( scarr );
#else
	int j, k, l;
//	double scarr[26];
	double **cpmxpd = doublework;
	int **cpmxpdn = intwork;
	double *scarr;
	scarr = calloc( nalphabets, sizeof( double ) );
	// simple
	if( initialize )
	{
		int count = 0;
		for( j=0; j<lgth2; j++ )
		{
			count = 0;
			for( l=0; l<nalphabets; l++ )
			{
				if( cpmx2[l][j] )
				{
					cpmxpd[count][j] = cpmx2[l][j];
					cpmxpdn[count][j] = l;
					count++;
				}
			}
			cpmxpdn[count][j] = -1;
		}
	}
	for( l=0; l<nalphabets; l++ )
	{
		scarr[l] = 0.0;
		for( k=0; k<nalphabets; k++ )
			scarr[l] += n_dis_consweight_multi[k][l] * cpmx1[k][i1];
//			scarr[l] += n_dis[k][l] * cpmx1[k][i1];
	}
	for( j=0; j<lgth2; j++ )
	{
		match[j] = 0.0;
		for( k=0; cpmxpdn[k][j]>-1; k++ )
			match[j] += scarr[cpmxpdn[k][j]] * cpmxpd[k][j];
	} 
#endif
}


static void fillzero( double *s, int l )
{
	while( l-- ) *s++ = 0.0;
}


static void match_calc_del( int **which, double ***matrices, double *match, int n1, char **seq1, double *eff1, int n2, char **seq2, double *eff2, int i1, int lgth2, int mid, int nmask, int *mask1, int *mask2 ) 
{
// osoi!
	int i, j, k, m;
	int c1, c2;
//	fprintf( stderr, "\nmatch_calc_dynamicmtx... %d", i1 );
//	fprintf( stderr, "\nseq1[0]=%s\n", seq1[0] );
//	fprintf( stderr, "\nseq2[0]=%s\n", seq2[0] );
//	for( i=0; i<n1; i++ ) for( j=0; j<n2; j++ )
//	{
//		if( flip ) reporterr( "in match_calc_slow, which[%d][%d] = %d\n", j, i, which[j][i] );
//		else       reporterr( "in match_calc_slow, which[%d][%d] = %d\n", i, j, which[i][j] );
//	}
	for( k=0; k<lgth2; k++ )
	{
		for( m=0; m<nmask; m++ )
		{
			i = mask1[m];
			j = mask2[m];
//			reporterr( "Deleting %d-%d (c=%d)\n", i, j, mid );
//			if( k==0 ) fprintf( stderr, "pairoffset[%d][%d] = %f\n", i, j, po );
			c1 = amino_n[(int)seq1[i][i1]];
			c2 = amino_n[(int)seq2[j][k]];
//			reporterr( "k=%d, c1=%d, c2=%d, seq1[i][i1]=%c, seq2[%d][%d]=%c\n", k, c1, c2, seq1[i][i1], j, k, seq2[j][k] );
			if( seq1[i][i1] == '-' || seq2[j][k] == '-' ) continue;
			if( c1 < 0 || c2 < 0 ) continue;
//			fprintf( stderr, "c1=%d, c2=%d\n", c1, c2 );
//			fprintf( stderr, "match[k] = %f -> ", match[k], mid );
			match[k] -= matrices[mid][c1][c2] * eff1[i] * eff2[j];
//			fprintf( stderr, "match[k] = %f (mid=%d)\n", match[k], mid );
		}
	}
//	fprintf( stderr, "done\n" );
	return;
}

static void match_calc_add( double **scoreingmtx, double *match, double **cpmx1, double **cpmx2, int i1, int lgth2, double **doublework, int **intwork, int initialize )
{
#if FASTMATCHCALC
//	fprintf( stderr, "\nmatch_calc... %d", i1 );
	int j, l;
//	double scarr[26];
	double **cpmxpd = doublework;
	int **cpmxpdn = intwork;
	double *matchpt, *cpmxpdpt, **cpmxpdptpt;
	int *cpmxpdnpt, **cpmxpdnptpt;
	double *scarr;
	scarr = calloc( nalphabets, sizeof( double ) );
	if( initialize )
	{
		int count = 0;
		for( j=0; j<lgth2; j++ )
		{
			count = 0;
			for( l=0; l<nalphabets; l++ )
			{
				if( cpmx2[l][j] )
				{
					cpmxpd[j][count] = cpmx2[l][j];
					cpmxpdn[j][count] = l;
					count++;
				}
			}
			cpmxpdn[j][count] = -1;
		}
	}

	{
		scarr_fill( scarr, scoreingmtx, cpmx1, i1 );
		matchpt = match;
		cpmxpdnptpt = cpmxpdn;
		cpmxpdptpt = cpmxpd;
		while( lgth2-- )
		{
//			*matchpt = 0.0;
			cpmxpdnpt = *cpmxpdnptpt++;
			cpmxpdpt = *cpmxpdptpt++;
			while( *cpmxpdnpt>-1 )
				*matchpt += scarr[*cpmxpdnpt++] * *cpmxpdpt++;
			matchpt++;
		} 
	}
	free( scarr );
//	fprintf( stderr, "done\n" );
#else
	int j, k, l;
//	double scarr[26];
	double **cpmxpd = doublework;
	int **cpmxpdn = intwork;
	double *scarr;
	scarr = calloc( nalphabets, sizeof( double ) );
// simple
	if( initialize )
	{
		int count = 0;
		for( j=0; j<lgth2; j++ )
		{
			count = 0;
			for( l=0; l<nalphabets; l++ )
			{
				if( cpmx2[l][j] )
				{
					cpmxpd[count][j] = cpmx2[l][j];
					cpmxpdn[count][j] = l;
					count++;
				}
			}
			cpmxpdn[count][j] = -1;
		}
	}
	scarr_fill( scarr, scoreingmtx, cpmx1, i1 );
	for( j=0; j<lgth2; j++ )
	{
		match[j] = 0.0;
		for( k=0; cpmxpdn[k][j]>-1; k++ )
			match[j] += scarr[cpmxpdn[k][j]] * cpmxpd[k][j];
	} 
	free( scarr );
#endif
}

static void Atracking_localhom( double *impwmpt, double *lasthorizontalw, double *lastverticalw, 
						char **seq1, char **seq2, 
                        char **mseq1, char **mseq2, 
                        int **ijp, int icyc, int jcyc,
						int start1, int end1, int start2, int end2,
						int *gapmap1, int *gapmap2,
						int *warpis, int *warpjs, int warpbase )
{
	int i, j, l, iin, jin, ifi, jfi, lgth1, lgth2, k, limk;
//	char gap[] = "-";
	char *gap;
	double wm;
	gap = newgapstr;
	lgth1 = strlen( seq1[0] );
	lgth2 = strlen( seq2[0] );

#if 0
	for( i=0; i<lgth1; i++ ) 
	{
		fprintf( stderr, "lastverticalw[%d] = %f\n", i, lastverticalw[i] );
	}
#endif
 
	if( outgap == 1 )
		;
	else
	{
		wm = lastverticalw[0];
		for( i=0; i<lgth1; i++ )
		{
			if( lastverticalw[i] >= wm )
			{
				wm = lastverticalw[i];
				iin = i; jin = lgth2-1;
				ijp[lgth1][lgth2] = +( lgth1 - i );
			}
		}
		for( j=0; j<lgth2; j++ )
		{
			if( lasthorizontalw[j] >= wm )
			{
				wm = lasthorizontalw[j];
				iin = lgth1-1; jin = j;
				ijp[lgth1][lgth2] = -( lgth2 - j );
			}
		}
	}

    for( i=0; i<lgth1+1; i++ ) 
    {
        ijp[i][0] = i + 1;
    }
    for( j=0; j<lgth2+1; j++ ) 
    {
        ijp[0][j] = -( j + 1 );
    }

	for( i=0; i<icyc; i++ )
	{
		mseq1[i] += lgth1+lgth2;
		*mseq1[i] = 0;
	}
	for( j=0; j<jcyc; j++ )
	{
		mseq2[j] += lgth1+lgth2;
		*mseq2[j] = 0;
	}
	iin = lgth1; jin = lgth2;
	*impwmpt = 0.0;
	limk = lgth1+lgth2+1;
	for( k=0; k<limk; k++ ) 
	{

		if( ijp[iin][jin] >= warpbase )
		{
			ifi = warpis[ijp[iin][jin]-warpbase];
			jfi = warpjs[ijp[iin][jin]-warpbase];
		}
		else if( ijp[iin][jin] < 0 ) 
		{
			ifi = iin-1; jfi = jin+ijp[iin][jin];
		}
		else if( ijp[iin][jin] > 0 )
		{
			ifi = iin-ijp[iin][jin]; jfi = jin-1;
		}
		else
		{
			ifi = iin-1; jfi = jin-1;
		}
		if( ifi == -warpbase && jfi == -warpbase )
		{
			l = iin;
			while( --l >= 0 )
			{
				for( i=0; i<icyc; i++ )
					*--mseq1[i] = seq1[i][l];
				for( j=0; j<jcyc; j++ ) 
					*--mseq2[j] = *gap;
				k++;
			}
			l= jin;
			while( --l >= 0 )
			{
				for( i=0; i<icyc; i++ ) 
					*--mseq1[i] = *gap;
				for( j=0; j<jcyc; j++ ) 
					*--mseq2[j] = seq2[j][l];
				k++;
			}
			break;
		}
		else
		{
			l = iin - ifi;
			while( --l ) 
			{
				for( i=0; i<icyc; i++ )
					*--mseq1[i] = seq1[i][ifi+l];
				for( j=0; j<jcyc; j++ ) 
					*--mseq2[j] = *gap;
				k++;
			}
			l= jin - jfi;
			while( --l )
			{
				for( i=0; i<icyc; i++ ) 
					*--mseq1[i] = *gap;
				for( j=0; j<jcyc; j++ ) 
					*--mseq2[j] = seq2[j][jfi+l];
				k++;
			}
		}
		if( iin != lgth1 && jin != lgth2 ) // ??
		{
			*impwmpt += (double)part_imp_match_out_sc( gapmap1[iin]+start1, gapmap2[jin]+start2 );
//			fprintf( stderr, "impwm = %f (iin=%d, jin=%d) seq1=%c, seq2=%c\n", *impwmpt, iin, jin, seq1[0][iin], seq2[0][jin] );
		}
		if( iin <= 0 || jin <= 0 ) break;
		for( i=0; i<icyc; i++ )
			*--mseq1[i] = seq1[i][ifi];
		for( j=0; j<jcyc; j++ )
			*--mseq2[j] = seq2[j][jfi];
		k++;
		iin = ifi; jin = jfi;
	}
}

static double Atracking( double *lasthorizontalw, double *lastverticalw, 
						char **seq1, char **seq2, 
                        char **mseq1, char **mseq2, 
                        int **ijp, int icyc, int jcyc,
						int *warpis, int *warpjs, int warpbase )
{
	int i, j, l, iin, jin, ifi, jfi, lgth1, lgth2, k, lastk, limk;
//	char gap[] = "-";
	char *gap;
	gap = newgapstr;
	double wm = 0.0;
	lgth1 = strlen( seq1[0] );
	lgth2 = strlen( seq2[0] );

#if 0
	for( i=0; i<lgth1; i++ ) 
	{
		fprintf( stderr, "lastverticalw[%d] = %f\n", i, lastverticalw[i] );
	}
#endif
 
	if( outgap == 1 )
		;
	else
	{
		wm = lastverticalw[0];
		for( i=0; i<lgth1; i++ )
		{
			if( lastverticalw[i] >= wm )
			{
				wm = lastverticalw[i];
				iin = i; jin = lgth2-1;
				ijp[lgth1][lgth2] = +( lgth1 - i );
			}
		}
		for( j=0; j<lgth2; j++ )
		{
			if( lasthorizontalw[j] >= wm )
			{
				wm = lasthorizontalw[j];
				iin = lgth1-1; jin = j;
				ijp[lgth1][lgth2] = -( lgth2 - j );
			}
		}
	}

    for( i=0; i<lgth1+1; i++ ) 
    {
        ijp[i][0] = i + 1;
    }
    for( j=0; j<lgth2+1; j++ ) 
    {
        ijp[0][j] = -( j + 1 );
    }

	for( i=0; i<icyc; i++ )
	{
		mseq1[i] += lgth1+lgth2;
		*mseq1[i] = 0;
	}
	for( j=0; j<jcyc; j++ )
	{
		mseq2[j] += lgth1+lgth2;
		*mseq2[j] = 0;
	}
	iin = lgth1; jin = lgth2;
	lastk = lgth1+lgth2;
	limk = lgth1+lgth2+1;
	for( k=0; k<limk; k++ ) 
	{
		if( ijp[iin][jin] >= warpbase )
		{
			ifi = warpis[ijp[iin][jin]-warpbase];
			jfi = warpjs[ijp[iin][jin]-warpbase];
		}
		else if( ijp[iin][jin] < 0 ) 
		{
			ifi = iin-1; jfi = jin+ijp[iin][jin];
		}
		else if( ijp[iin][jin] > 0 )
		{
			ifi = iin-ijp[iin][jin]; jfi = jin-1;
		}
		else
		{
			ifi = iin-1; jfi = jin-1;
		}
		if( ifi == -warpbase && jfi == -warpbase )
		{
			l = iin;
			while( --l >= 0 )
			{
				for( i=0; i<icyc; i++ )
					*--mseq1[i] = seq1[i][l];
				for( j=0; j<jcyc; j++ ) 
					*--mseq2[j] = *gap;
				k++;
			}
			l= jin;
			while( --l >= 0 )
			{
				for( i=0; i<icyc; i++ ) 
					*--mseq1[i] = *gap;
				for( j=0; j<jcyc; j++ ) 
					*--mseq2[j] = seq2[j][l];
				k++;
			}
			break;
		}
		else
		{
			l = iin - ifi;
			while( --l ) 
			{
				for( i=0; i<icyc; i++ )
					*--mseq1[i] = seq1[i][ifi+l];
				for( j=0; j<jcyc; j++ ) 
					*--mseq2[j] = *gap;
				k++;
			}
			l= jin - jfi;
			while( --l )
			{
				for( i=0; i<icyc; i++ ) 
					*--mseq1[i] = *gap;
				for( j=0; j<jcyc; j++ ) 
					*--mseq2[j] = seq2[j][jfi+l];
				k++;
			}
		}

		if( iin <= 0 || jin <= 0 ) break;
		for( i=0; i<icyc; i++ ) 
			*--mseq1[i] = seq1[i][ifi];
		for( j=0; j<jcyc; j++ ) 
			*--mseq2[j] = seq2[j][jfi];
		k++;
		iin = ifi; jin = jfi;
	}
	return( 0.0 );
}

/*
 * Atracking_localhom_fast() below is Atracking_localhom() in two steps.  The traceback only
 * records, for every column of the result from the last to the first, the residue position each
 * group contributes (col1[], col2[]: a position, or -1 for a gap).  The sequences are then
 * written one at a time, instead of one column at a time across all sequences.  The characters
 * written are the same.
 */
static TLS int *atcolbuf = NULL; /* col1 and col2, kept between calls */
static TLS size_t atcolalloc = 0;

/* Do the non-negative entries of col[0..ncol) run first, first+1, first+2, ...? */
static int at_consecutive( int *col, int ncol, int *first )
{
	int c, next = -1;
	*first = 0;
	for( c=0; c<ncol; c++ ) if( col[c] >= 0 )
	{
		if( next < 0 ) *first = next = col[c];
		if( col[c] != next ) return( 0 );
		next++;
	}
	return( 1 );
}

/*
 * at_expand: for a col[] whose residue positions run first, first+1, ... (at_consecutive),
 *     d[c] = ( col[c] >= 0 ) ? *s++ : gapc     with s = seq[r] + first, for every row r,
 * i.e. the row's next residues in order into the non-gap columns.  This depends on col[] only
 * through which columns hold residues, which is the same for every row of the call, so that
 * pattern is prepared once per call:
 *  - with AVX-512 VBMI2: one 64-bit mask per 64 columns, and each row is expanded 64 columns
 *    at a time;
 *  - otherwise (at_expand_fast), runs of residue / gap columns, by memcpy / memset when the runs
 *    are long; else, with SSE4.1 (pshufb), per 16-column chunk a shuffle control (residue lane c
 *    takes source byte k = number of residues before c in the chunk, gap lanes 0x80 -> 0) and a
 *    gap fill (gapc in the gap lanes, 0 elsewhere): a chunk of a row is then one 16-byte load at
 *    s + (residues before the chunk), pshufb, or, store.  A load is only used while it stays
 *    inside the row's lgth bytes; later columns take the byte loop from the same position.
 * Only bytes are moved: every byte equals the byte loop's.
 * lgth: the length of every seq[r].
 */
#if !defined(MAFFT_AVX512_VBMI2)
#define AT_STACKCH 128
#if defined(MAFFT_SSE41)
#define AT_RUNLEN 24 /* runs of this average length are copied as runs; shorter ones go to pshufb */
#else
#define AT_RUNLEN 8  /* ... shorter ones go to the byte loop */
#endif
/* Returns 0 (nothing written) when it cannot run; the caller then takes the byte loop. */
static int at_expand_fast( char **seq, char **mseq, int n, int *col, int ncol, int cp, int first, char gapc, int lgth )
{
	int r, c;
	int nrun = 0;
	if( ncol == 0 )
	{
		for( r=0; r<n; r++ ) { mseq[r] += cp; mseq[r][0] = 0; }
		return( 1 );
	}
	for( c=0; c<ncol; c++ ) if( c == 0 || ( col[c] >= 0 ) != ( col[c-1] >= 0 ) ) nrun++;
	if( nrun == 1 && col[0] >= 0 )
	{
		for( r=0; r<n; r++ )
		{
			char *s0 = seq[r] + first, *d;
			mseq[r] += cp;
			d = mseq[r];
			memcpy( d, s0, (size_t)ncol );
			d[ncol] = 0;
		}
		return( 1 );
	}
	if( nrun == 1 || nrun * AT_RUNLEN <= ncol )
	{
		int i;
		int stkrun[2*AT_STACKCH], *run = stkrun; /* run i: length run[2i], residues (1) or gaps (0) run[2i+1] */
		void *heap = NULL;
		if( nrun > AT_STACKCH )
		{
			heap = run = malloc( sizeof( int ) * 2 * (size_t)nrun );
			if( !run ) return( 0 );
		}
		for( c=0, i=-1; c<ncol; c++ )
		{
			if( c == 0 || ( col[c] >= 0 ) != ( col[c-1] >= 0 ) ) { i++; run[2*i] = 0; run[2*i+1] = ( col[c] >= 0 ); }
			run[2*i]++;
		}
		for( r=0; r<n; r++ )
		{
			char *s0 = seq[r] + first, *s = s0, *d, *e;
			mseq[r] += cp;
			e = d = mseq[r];
			for( i=0; i<nrun; i++ )
			{
				int len = run[2*i];
				if( run[2*i+1] ) { memcpy( e, s, (size_t)len ); s += len; }
				else memset( e, gapc, (size_t)len );
				e += len;
			}
			d[ncol] = 0;
		}
		free( heap );
		return( 1 );
	}
#if defined(MAFFT_SSE41)
	{
		int nch = ncol / 16, nvec, ch;
		__m128i stk[2*AT_STACKCH], *ctl = stk;
		int stkoff[AT_STACKCH+1], *off = stkoff;
		void *heap = NULL;
		if( nch > AT_STACKCH )
		{
			heap = malloc( ( sizeof( __m128i ) * 2 + sizeof( int ) ) * (size_t)( nch + 1 ) + 16 );
			if( !heap ) return( 0 );
			ctl = (__m128i *)( ( (uintptr_t)heap + 15 ) & ~(uintptr_t)15 );
			off = (int *)( ctl + 2 * (size_t)( nch + 1 ) );
		}
		off[0] = 0;
		for( ch=0; ch<nch; ch++ )
		{
			unsigned char sh[16], gf[16];
			int k = 0;
			for( c=0; c<16; c++ )
			{
				if( col[16*ch+c] >= 0 ) { sh[c] = (unsigned char)k++; gf[c] = 0; }
				else { sh[c] = 0x80; gf[c] = (unsigned char)gapc; }
			}
			ctl[2*ch] = _mm_loadu_si128( (__m128i *)sh );
			ctl[2*ch+1] = _mm_loadu_si128( (__m128i *)gf );
			off[ch+1] = off[ch] + k;
		}
		/* chunks whose 16-byte load s+off[ch] .. s+off[ch]+15 lies within the row (lgth bytes) */
		for( nvec=0; nvec<nch && first + off[nvec] + 16 <= lgth; nvec++ ) ;
		for( r=0; r<n; r++ )
		{
			char *s0 = seq[r] + first, *s, *d;
			mseq[r] += cp;
			d = mseq[r];
			for( ch=0; ch<nvec; ch++ )
			{
				__m128i x = _mm_loadu_si128( (__m128i *)( s0 + off[ch] ) );
				x = _mm_or_si128( _mm_shuffle_epi8( x, ctl[2*ch] ), ctl[2*ch+1] );
				_mm_storeu_si128( (__m128i *)( d + 16*ch ), x );
			}
			s = s0 + off[nvec];
			for( c=16*nvec; c<ncol; c++ ) d[c] = ( col[c] >= 0 ) ? *s++ : gapc;
			d[ncol] = 0;
		}
		free( heap );
		return( 1 );
	}
#else
	(void)lgth;
	return( 0 );
#endif
}
#endif

static void at_expand( char **seq, char **mseq, int n, int *col, int ncol, int cp, int first, char gapc, int lgth )
{
	int r, c;
#if defined(MAFFT_AVX512_VBMI2)
	(void)lgth;
	int nw = ( ncol + 63 ) / 64, w;
	unsigned long long *m = malloc( sizeof( unsigned long long ) * ( nw + 1 ) );
	const __m512i vgap = _mm512_set1_epi8( gapc );
	if( !m ) ErrorExit( "Cannot allocate memory." );
	for( w=0; w<nw; w++ )
	{
		unsigned long long mm = 0;
		for( c=0; c<64 && w*64+c<ncol; c+=16 )
		{
			int k = ncol - w*64 - c;
			__mmask16 lm = ( k >= 16 ) ? 0xffff : (__mmask16)( ( 1u << k ) - 1 );
			mm |= (unsigned long long)_mm512_mask_cmpge_epi32_mask( lm, _mm512_maskz_loadu_epi32( lm, col + w*64 + c ),
			                                                        _mm512_setzero_si512() ) << c;
		}
		m[w] = mm;
	}
	for( r=0; r<n; r++ )
	{
		char *s = seq[r] + first, *d;
		mseq[r] += cp;
		d = mseq[r];
		for( w=0; w<nw; w++ )
		{
			int k = __builtin_popcountll( m[w] );
			__m512i x = _mm512_maskz_loadu_epi8( ( k >= 64 ) ? ~0ULL : ( ( 1ULL << k ) - 1 ), s );
			x = _mm512_mask_blend_epi8( m[w], vgap, _mm512_maskz_expand_epi8( m[w], x ) );
			if( w*64 + 64 <= ncol ) _mm512_storeu_si512( (void *)( d + w*64 ), x );
			else _mm512_mask_storeu_epi8( d + w*64, ( 1ULL << ( ncol - w*64 ) ) - 1, x );
			s += k;
		}
		d[ncol] = 0;
	}
	free( m );
#else
	if( at_expand_fast( seq, mseq, n, col, ncol, cp, first, gapc, lgth ) ) return;
	for( r=0; r<n; r++ )
	{
		char *s = seq[r] + first, *d;
		mseq[r] += cp;
		d = mseq[r];
		for( c=0; c<ncol; c++ ) d[c] = ( col[c] >= 0 ) ? *s++ : gapc;
		d[ncol] = 0;
	}
#endif
}

/* Atracking_localhom(), see above.  A self-check build also runs the original and compares. */
static void Atracking_localhom_fast( double *impwmpt, double *lasthorizontalw, double *lastverticalw,
                                     char **seq1, char **seq2,
                                     char **mseq1, char **mseq2,
                                     int **ijp, int icyc, int jcyc,
                                     int start1, int end1, int start2, int end2,
                                     int *gapmap1, int *gapmap2,
                                     int *warpis, int *warpjs, int warpbase )
{
	int i, j, l, iin, jin, ifi, jfi, lgth1, lgth2, k, limk;
	int *col1, *col2, cp;
	char *gap;
	double wm;
	gap = newgapstr;
	lgth1 = strlen( seq1[0] );
	lgth2 = strlen( seq2[0] );

	if( outgap == 1 )
		;
	else
	{
		wm = lastverticalw[0];
		for( i=0; i<lgth1; i++ )
		{
			if( lastverticalw[i] >= wm )
			{
				wm = lastverticalw[i];
				iin = i; jin = lgth2-1;
				ijp[lgth1][lgth2] = +( lgth1 - i );
			}
		}
		for( j=0; j<lgth2; j++ )
		{
			if( lasthorizontalw[j] >= wm )
			{
				wm = lasthorizontalw[j];
				iin = lgth1-1; jin = j;
				ijp[lgth1][lgth2] = -( lgth2 - j );
			}
		}
	}

    for( i=0; i<lgth1+1; i++ )
    {
        ijp[i][0] = i + 1;
    }
    for( j=0; j<lgth2+1; j++ )
    {
        ijp[0][j] = -( j + 1 );
    }

	if( atcolalloc < (size_t)( lgth1+lgth2+2 ) )
	{
		free( atcolbuf );
		atcolalloc = (size_t)( lgth1+lgth2+2 ) + ( (size_t)( lgth1+lgth2+2 ) >> 2 );
		atcolbuf = malloc( sizeof( int ) * 2 * atcolalloc );
		if( !atcolbuf ) { atcolalloc = 0; ErrorExit( "Cannot allocate memory." ); }
	}
	col1 = atcolbuf; col2 = atcolbuf + atcolalloc;
	cp = lgth1+lgth2;
	iin = lgth1; jin = lgth2;
	*impwmpt = 0.0;
	limk = lgth1+lgth2+1;
	for( k=0; k<limk; k++ )
	{

		if( ijp[iin][jin] >= warpbase )
		{
			ifi = warpis[ijp[iin][jin]-warpbase];
			jfi = warpjs[ijp[iin][jin]-warpbase];
		}
		else if( ijp[iin][jin] < 0 )
		{
			ifi = iin-1; jfi = jin+ijp[iin][jin];
		}
		else if( ijp[iin][jin] > 0 )
		{
			ifi = iin-ijp[iin][jin]; jfi = jin-1;
		}
		else
		{
			ifi = iin-1; jfi = jin-1;
		}
		if( ifi == -warpbase && jfi == -warpbase )
		{
			l = iin;
			while( --l >= 0 )
			{
				--cp; col1[cp] = l; col2[cp] = -1;
				k++;
			}
			l= jin;
			while( --l >= 0 )
			{
				--cp; col1[cp] = -1; col2[cp] = l;
				k++;
			}
			break;
		}
		else
		{
			l = iin - ifi;
			while( --l )
			{
				--cp; col1[cp] = ifi+l; col2[cp] = -1;
				k++;
			}
			l= jin - jfi;
			while( --l )
			{
				--cp; col1[cp] = -1; col2[cp] = jfi+l;
				k++;
			}
		}
		if( iin != lgth1 && jin != lgth2 ) // ??
		{
			*impwmpt += (double)part_imp_match_out_sc( gapmap1[iin]+start1, gapmap2[jin]+start2 );
		}
		if( iin <= 0 || jin <= 0 ) break;
		--cp; col1[cp] = ifi; col2[cp] = jfi;
		k++;
		iin = ifi; jin = jfi;
	}
	{
		int c, ncol = lgth1+lgth2-cp;
		int f1, f2;
		if( at_consecutive( col1 + cp, ncol, &f1 ) && at_consecutive( col2 + cp, ncol, &f2 ) )
		{
			at_expand( seq1, mseq1, icyc, col1 + cp, ncol, cp, f1, *gap, lgth1 );
			at_expand( seq2, mseq2, jcyc, col2 + cp, ncol, cp, f2, *gap, lgth2 );
		}
		else
		{
			/* a path with jumps (trywarp): each column by its recorded position */
			for( i=0; i<icyc; i++ )
			{
				char *d, *s = seq1[i];
				mseq1[i] += cp;
				d = mseq1[i];
				for( c=0; c<ncol; c++ ) d[c] = ( col1[cp+c] >= 0 ) ? s[col1[cp+c]] : *gap;
				d[ncol] = 0;
			}
			for( j=0; j<jcyc; j++ )
			{
				char *d, *s = seq2[j];
				mseq2[j] += cp;
				d = mseq2[j];
				for( c=0; c<ncol; c++ ) d[c] = ( col2[cp+c] >= 0 ) ? s[col2[cp+c]] : *gap;
				d[ncol] = 0;
			}
		}
	}

	if( MAFFT_SELFCHECK )
	{
		/* the original function, writing to buffers of its own */
		char **ref = AllocateCharMtx( icyc+jcyc, lgth1+lgth2+1 );
		char **ref1 = AllocateCharMtx( icyc, 0 );
		char **ref2 = AllocateCharMtx( jcyc, 0 );
		double refimpwm;
		for( i=0; i<icyc; i++ ) ref1[i] = ref[i];
		for( j=0; j<jcyc; j++ ) ref2[j] = ref[icyc+j];
		Atracking_localhom( &refimpwm, lasthorizontalw, lastverticalw, seq1, seq2, ref1, ref2, ijp, icyc, jcyc,
		                    start1, end1, start2, end2, gapmap1, gapmap2, warpis, warpjs, warpbase );
		for( i=0; i<icyc; i++ )
			if( strcmp( mseq1[i], ref1[i] ) ) SELFCHECK_FAIL( "sequence %d of group 1 differs from Atracking_localhom", i );
		for( j=0; j<jcyc; j++ )
			if( strcmp( mseq2[j], ref2[j] ) ) SELFCHECK_FAIL( "sequence %d of group 2 differs from Atracking_localhom", j );
		if( memcmp( impwmpt, &refimpwm, sizeof( double ) ) )
			SELFCHECK_FAIL( "impwm %.17g differs from Atracking_localhom's %.17g", *impwmpt, refimpwm );
		free( ref1 );
		free( ref2 );
		FreeCharMtx( ref );
	}
}

/*
 * One row of the partA__align fill, for trywarp == 0 and USE_PENALTY_EX == 0.  It gives every
 * array the values the j-loop of partA__align gives it.
 *
 * In that loop every candidate for cell (i,j) comes from row i-1 (prev[]), except the horizontal
 * state mi/mpi, and without the extension penalty mi is only a running maximum of
 * prev[j-1] + ogcp2[j] * gf1vapre (a later j replaces an earlier one only if strictly greater).
 * So the running maximum is computed first for the whole row (MI[j], MPI[j]: mi, mpi as cell j
 * reads them) and the cells are then independent of each other.  The comparisons are the same
 * '>' in the same order, so ties resolve the same way, and each a*b+c is rounded as the compiler
 * rounds it in the original expression (MULADD and its vector forms, see mafft_simd.h).
 *
 * This is the kernel of every build except x86-64 with AVX2 and without AVX-512, where
 * partA_row_avx2 below is used and this function, compiled to its scalar loops, is the reference
 * of the self-check.
 */
static void partA_row_portable( int i, int lgth2, double *prev, double *cur, double *m, int *mp, int *ijrow,
                                double *fgcp2, double *ogcp2, double *gapfreq2,
                                double fgcp1va, double ogcp1va, double gf1va, double gf1vapre, double mi0,
                                double *MI, int *MPI )
{
	int j, bi = 0;
	double best = mi0, g;

	MI[1] = mi0; MPI[1] = 0;
	j = 1;
#if defined(MAFFT_AVX512)
	/* The scan loop below, 8 at a time, as a prefix scan over (value, position) pairs: a later pair
	   replaces an earlier one only if its value is strictly greater (ties keep the earlier, as '>'
	   does), which is associative.  The block is scanned on its own (three shift, compare and
	   blend steps), then the carry from the earlier blocks is applied to every lane, and to the
	   last lane to make the next carry.  Blends, not max, so that zeros of either sign and equal
	   values resolve as in the scalar loop. */
	{
		__m512d cv = _mm512_set1_pd( best ), vpre = _mm512_set1_pd( gf1vapre );
		__m256i ck = _mm256_set1_epi32( bi ), vk = _mm256_setr_epi32( 0, 1, 2, 3, 4, 5, 6, 7 );
		__m256i veight = _mm256_set1_epi32( 8 );
		const __m512i l7 = _mm512_set1_epi64( 7 );
		const __m256i l7i = _mm256_set1_epi32( 7 );
		const __m512d ninf = _mm512_set1_pd( -INFINITY );
		for( ; j+8<=lgth2; j+=8 )
		{
			__m512d x = VMULADD( _mm512_loadu_pd( ogcp2 + j ), vpre, _mm512_loadu_pd( prev + j - 1 ) ), e, tot;
			__m256i t = vk, f, ttot;
			__mmask8 c;
			e = _mm512_castsi512_pd( _mm512_alignr_epi64( _mm512_castpd_si512( x ), _mm512_castpd_si512( ninf ), 7 ) );
			f = _mm256_alignr_epi32( t, vk, 7 );
			c = _mm512_mask_cmp_pd_mask( 0xfe, x, e, _CMP_GT_OQ );
			x = _mm512_mask_blend_pd( c | 1, e, x );
			t = _mm256_mask_blend_epi32( c | 1, f, t );
			e = _mm512_castsi512_pd( _mm512_alignr_epi64( _mm512_castpd_si512( x ), _mm512_castpd_si512( ninf ), 6 ) );
			f = _mm256_alignr_epi32( t, vk, 6 );
			c = _mm512_mask_cmp_pd_mask( 0xfc, x, e, _CMP_GT_OQ );
			x = _mm512_mask_blend_pd( c | 3, e, x );
			t = _mm256_mask_blend_epi32( c | 3, f, t );
			e = _mm512_castsi512_pd( _mm512_alignr_epi64( _mm512_castpd_si512( x ), _mm512_castpd_si512( ninf ), 4 ) );
			f = _mm256_alignr_epi32( t, vk, 4 );
			c = _mm512_mask_cmp_pd_mask( 0xf0, x, e, _CMP_GT_OQ );
			x = _mm512_mask_blend_pd( c | 0xf, e, x );
			t = _mm256_mask_blend_epi32( c | 0xf, f, t );
			tot = _mm512_permutexvar_pd( l7, x ); ttot = _mm256_permutexvar_epi32( l7i, t );
			c = _mm512_cmp_pd_mask( x, cv, _CMP_GT_OQ );
			x = _mm512_mask_blend_pd( c, cv, x );
			t = _mm256_mask_blend_epi32( c, ck, t );
			_mm512_storeu_pd( MI + j + 1, x );
			_mm256_storeu_si256( (__m256i *)( MPI + j + 1 ), t );
			c = _mm512_cmp_pd_mask( tot, cv, _CMP_GT_OQ );
			cv = _mm512_mask_blend_pd( c, cv, tot );
			ck = _mm256_mask_blend_epi32( c, ck, ttot );
			vk = _mm256_add_epi32( vk, veight );
		}
		best = _mm512_cvtsd_f64( cv ); bi = _mm256_cvtsi256_si32( ck );
	}
#endif
	for( ; j<lgth2; j++ )
	{
		g = MULADD( ogcp2[j], gf1vapre, prev[j-1] );
		if( g > best ) { best = g; bi = j-1; }
		MI[j+1] = best; MPI[j+1] = bi;
	}

	j = 1;
#if defined(MAFFT_A64)
	/* The cell loop below, 2 cells at a time; NMULADD rounds like MULADD. */
	{
		float64x2_t vgf1va = vdupq_n_f64( gf1va ), vfgcp1va = vdupq_n_f64( fgcp1va ), vogcp1va = vdupq_n_f64( ogcp1va );
		int32x2_t vi = vdup_n_s32( i ), vi1 = vdup_n_s32( i-1 ), vzero = vdup_n_s32( 0 ), vtwo = vdup_n_s32( 2 );
		int32x2_t vj = { 1, 2 };
		for( ; j+1<=lgth2; j+=2 )
		{
			float64x2_t p = vld1q_f64( prev + j - 1 );
			float64x2_t wm, g1, g3, g4, mv;
			uint64x2_t c;
			int32x2_t ij, mpv;

			g1 = NMULADD( vld1q_f64( fgcp2 + j - 1 ), vgf1va, vld1q_f64( MI + j ) );
			c = vcgtq_f64( g1, p );
			wm = vbslq_f64( c, g1, p );
			ij = vbsl_s32( vmovn_u64( c ), vsub_s32( vld1_s32( MPI + j ), vj ), vzero );

			mv = vld1q_f64( m + j );
			mpv = vld1_s32( mp + j );
			g3 = NMULADD( vfgcp1va, vld1q_f64( gapfreq2 + j ), mv );
			c = vcgtq_f64( g3, wm );
			wm = vbslq_f64( c, g3, wm );
			ij = vbsl_s32( vmovn_u64( c ), vsub_s32( vi, mpv ), ij );

			g4 = NMULADD( vogcp1va, vld1q_f64( gapfreq2 + j - 1 ), p );
			c = vcgtq_f64( g4, mv );
			vst1q_f64( m + j, vbslq_f64( c, g4, mv ) );
			vst1_s32( mp + j, vbsl_s32( vmovn_u64( c ), vi1, mpv ) );

			vst1q_f64( cur + j, vaddq_f64( vld1q_f64( cur + j ), wm ) );
			vst1_s32( ijrow + j, ij );
			vj = vadd_s32( vj, vtwo );
		}
	}
#elif defined(MAFFT_AVX512)
	/* The cell loop below, 8 cells at a time; VMULADD rounds like MULADD. */
	{
		__m512d vgf1va = _mm512_set1_pd( gf1va ), vfgcp1va = _mm512_set1_pd( fgcp1va ), vogcp1va = _mm512_set1_pd( ogcp1va );
		__m256i vi = _mm256_set1_epi32( i ), vi1 = _mm256_set1_epi32( i-1 ), veight = _mm256_set1_epi32( 8 );
		__m256i vj = _mm256_setr_epi32( 1, 2, 3, 4, 5, 6, 7, 8 );
		for( ; j+7<=lgth2; j+=8 )
		{
			__m512d p = _mm512_loadu_pd( prev + j - 1 );
			__m512d wm, g1, g3, g4, mv;
			__mmask8 c;
			__m256i ij, mpv;

			g1 = VMULADD( _mm512_loadu_pd( fgcp2 + j - 1 ), vgf1va, _mm512_loadu_pd( MI + j ) );
			c = _mm512_cmp_pd_mask( g1, p, _CMP_GT_OQ );
			wm = _mm512_mask_blend_pd( c, p, g1 );
			ij = _mm256_maskz_sub_epi32( c, _mm256_loadu_si256( (__m256i *)( MPI + j ) ), vj );

			mv = _mm512_loadu_pd( m + j );
			mpv = _mm256_loadu_si256( (__m256i *)( mp + j ) );
			g3 = VMULADD( vfgcp1va, _mm512_loadu_pd( gapfreq2 + j ), mv );
			c = _mm512_cmp_pd_mask( g3, wm, _CMP_GT_OQ );
			wm = _mm512_mask_blend_pd( c, wm, g3 );
			ij = _mm256_mask_blend_epi32( c, ij, _mm256_sub_epi32( vi, mpv ) );

			g4 = VMULADD( vogcp1va, _mm512_loadu_pd( gapfreq2 + j - 1 ), p );
			c = _mm512_cmp_pd_mask( g4, mv, _CMP_GT_OQ );
			_mm512_storeu_pd( m + j, _mm512_mask_blend_pd( c, mv, g4 ) );
			_mm256_storeu_si256( (__m256i *)( mp + j ), _mm256_mask_blend_epi32( c, mpv, vi1 ) );

			_mm512_storeu_pd( cur + j, _mm512_add_pd( _mm512_loadu_pd( cur + j ), wm ) );
			_mm256_storeu_si256( (__m256i *)( ijrow + j ), ij );
			vj = _mm256_add_epi32( vj, veight );
		}
	}
#endif
	for( ; j<=lgth2; j++ )
	{
		double p = prev[j-1], wm = p;
		int ij = 0;
		g = MULADD( fgcp2[j-1], gf1va, MI[j] );
		if( g > wm ) { wm = g; ij = -( j - MPI[j] ); }
		g = MULADD( fgcp1va, gapfreq2[j], m[j] );
		if( g > wm ) { wm = g; ij = +( i - mp[j] ); }
		g = MULADD( ogcp1va, gapfreq2[j-1], p );
		if( g > m[j] ) { m[j] = g; mp[j] = i-1; }
		cur[j] += wm;
		ijrow[j] = ij;
	}
}

#if defined(MAFFT_AVX2_PATHS) && !defined(MAFFT_AVX512)
/*
 * a > b ? a : b on 4 doubles, the value that _mm256_blendv_pd( b, a, _mm256_cmp_pd( a, b,
 * _CMP_GT_OQ ) ) selects, in one instruction: VMAXPD returns its second operand unless the first
 * is greater, so for a NaN in either operand and for zeros of either sign it returns b, as the
 * compare and blend does.  The operands do not commute; gcc and clang keep their order unless
 * -ffast-math is given.
 */
#define PARTA_GTSEL( a, b ) _mm256_max_pd( (a), (b) )

/*
 * Self-check of PARTA_GTSEL against the compare and blend, on zeros of both signs, NaNs,
 * infinities and denormals.  The row-by-row self-check in partA_row cannot stand in for it: real
 * rows hardly ever hold a NaN or two zeros of different sign in one comparison, so a compiler that
 * exchanged the operands of the maximum would pass there.
 */
static void partA_gtsel_selfcheck( void )
{
	static const double va[] = { 0.0, -0.0, NAN, 1.0, -0.0, 0.0, NAN, -INFINITY,
	                             2.0, 1.0, INFINITY, -1.0, 1.0, -NAN, 5e-324, -5e-324 };
	static const double vb[] = { -0.0, 0.0, 1.0, NAN, -0.0, 0.0, -NAN, NAN,
	                             1.0, 2.0, INFINITY, -INFINITY, 1.0, NAN, -5e-324, 5e-324 };
	volatile double a[16], b[16];
	double r1[4], r2[4], ta[4], tb[4];
	int k, q;
	for( k=0; k<16; k++ ) { a[k] = va[k]; b[k] = vb[k]; }
	for( k=0; k<16; k+=4 )
	{
		__m256d x, y;
		for( q=0; q<4; q++ ) { ta[q] = a[k+q]; tb[q] = b[k+q]; }
		x = _mm256_loadu_pd( ta ); y = _mm256_loadu_pd( tb );
		_mm256_storeu_pd( r1, PARTA_GTSEL( x, y ) );
		_mm256_storeu_pd( r2, _mm256_blendv_pd( y, x, _mm256_cmp_pd( x, y, _CMP_GT_OQ ) ) );
		if( memcmp( r1, r2, sizeof( r1 ) ) )
			SELFCHECK_FAIL( "PARTA_GTSEL differs from compare and blend (operands %d..%d)", k, k+3 );
	}
}

/*
 * partA_row_portable in a single pass, 4 cells at a time.  The running maximum of a block of 4
 * is made as a prefix scan over (value, position) pairs -- a later pair replaces an earlier one
 * only if its value is strictly greater, which is associative, so two shift and compare steps
 * and the carry from the earlier blocks give each lane the scalar loop's value and position
 * (values selected with PARTA_GTSEL, positions with the compare mask).  That leaves
 * MI[j+1..j+4] and MPI[j+1..j+4] in registers; shifted by one lane with the carry
 * (which is MI[j], MPI[j]) they are the MI[j..j+3], MPI[j..j+3] that the cell loop of
 * partA_row_portable reads.  Every multiply-add has the operands of partA_row_portable
 * (VMULADD4/MULADD), prev[] is loaded once, and no array written here (cur, m, mp, ijrow) is
 * one that is read as an input of a later cell (prev, fgcp2, ogcp2, gapfreq2 are separate arrays),
 * so each stored value is the same.
 * *lastmi, *lastmpi receive the final horizontal state (MI[lgth2], MPI[lgth2]) for the self-check.
 */
static void partA_row_avx2( int i, int lgth2, double *prev, double *cur, double *m, int *mp, int *ijrow,
                            double *fgcp2, double *ogcp2, double *gapfreq2,
                            double fgcp1va, double ogcp1va, double gf1va, double gf1vapre, double mi0,
                            double *lastmi, int *lastmpi )
{
	int j = 1, bi = 0;
	double best = mi0, g;
	__m256d cv = _mm256_set1_pd( best ), vpre = _mm256_set1_pd( gf1vapre );
	__m256d vgf1va = _mm256_set1_pd( gf1va ), vfgcp1va = _mm256_set1_pd( fgcp1va ), vogcp1va = _mm256_set1_pd( ogcp1va );
	__m128i ck = _mm_set1_epi32( bi ), vk = _mm_setr_epi32( 0, 1, 2, 3 ), vfour = _mm_set1_epi32( 4 );
	__m128i vi = _mm_set1_epi32( i ), vi1 = _mm_set1_epi32( i-1 );
	__m128i vj = _mm_setr_epi32( 1, 2, 3, 4 );

	for( ; j+4<=lgth2; j+=4 )
	{
		__m256d p = _mm256_loadu_pd( prev + j - 1 );
		__m256d x = VMULADD4( _mm256_loadu_pd( ogcp2 + j ), vpre, p ), e, c, total, mi_vec;
		__m128i t = vk, f, totalpos, mpi_vec;
		__m256d wm, g1, g3, g4, mv;
		__m128i ij, mpv;

		/* the scan of this block alone: lane k against lane k-1, then against lane k-2.  A lane
		   with no such earlier lane is compared with lane 0, which leaves it unchanged (lane 0
		   itself is not greater than itself; lane 1 after the first step is the pair (x0,x1)
		   scanned, either greater than x0 and kept or x0's own value and position). */
		e = _mm256_permute4x64_pd( x, 0x90 ); f = _mm_shuffle_epi32( t, 0x90 );
		c = _mm256_cmp_pd( x, e, _CMP_GT_OQ );
		x = PARTA_GTSEL( x, e ); t = _mm_blendv_epi8( f, t, PACKMASK4( c ) );
		e = _mm256_permute4x64_pd( x, 0x40 ); f = _mm_shuffle_epi32( t, 0x40 );
		c = _mm256_cmp_pd( x, e, _CMP_GT_OQ );
		x = PARTA_GTSEL( x, e ); t = _mm_blendv_epi8( f, t, PACKMASK4( c ) );
		total = _mm256_permute4x64_pd( x, 0xff ); totalpos = _mm_shuffle_epi32( t, 0xff );
		/* merge the carry: x = MI[j+1..j+4], t = MPI[j+1..j+4] */
		c = _mm256_cmp_pd( x, cv, _CMP_GT_OQ );
		x = PARTA_GTSEL( x, cv ); t = _mm_blendv_epi8( ck, t, PACKMASK4( c ) );
		/* MI[j..j+3] = { carry, x[0..2] }, MPI[j..j+3] = { carry, t[0..2] } (cv and ck are uniform) */
		mi_vec = _mm256_blend_pd( _mm256_permute4x64_pd( x, 0x90 ), cv, 0x1 );
		mpi_vec = _mm_alignr_epi8( t, ck, 12 );
		/* the carry for the next block, MI[j+4], MPI[j+4]: the only loop-carried chain */
		c = _mm256_cmp_pd( total, cv, _CMP_GT_OQ );
		cv = PARTA_GTSEL( total, cv ); ck = _mm_blendv_epi8( ck, totalpos, PACKMASK4( c ) );

		/* cells j..j+3, as the cell loop of partA_row_portable */
		g1 = VMULADD4( _mm256_loadu_pd( fgcp2 + j - 1 ), vgf1va, mi_vec );
		c = _mm256_cmp_pd( g1, p, _CMP_GT_OQ );
		wm = PARTA_GTSEL( g1, p );
		ij = _mm_and_si128( PACKMASK4( c ), _mm_sub_epi32( mpi_vec, vj ) );

		mv = _mm256_loadu_pd( m + j );
		mpv = _mm_loadu_si128( (__m128i *)( mp + j ) );
		g3 = VMULADD4( vfgcp1va, _mm256_loadu_pd( gapfreq2 + j ), mv );
		c = _mm256_cmp_pd( g3, wm, _CMP_GT_OQ );
		wm = PARTA_GTSEL( g3, wm );
		ij = _mm_blendv_epi8( ij, _mm_sub_epi32( vi, mpv ), PACKMASK4( c ) );

		g4 = VMULADD4( vogcp1va, _mm256_loadu_pd( gapfreq2 + j - 1 ), p );
		c = _mm256_cmp_pd( g4, mv, _CMP_GT_OQ );
		_mm256_storeu_pd( m + j, PARTA_GTSEL( g4, mv ) );
		_mm_storeu_si128( (__m128i *)( mp + j ), _mm_blendv_epi8( mpv, vi1, PACKMASK4( c ) ) );

		_mm256_storeu_pd( cur + j, _mm256_add_pd( _mm256_loadu_pd( cur + j ), wm ) );
		_mm_storeu_si128( (__m128i *)( ijrow + j ), ij );
		vk = _mm_add_epi32( vk, vfour );
		vj = _mm_add_epi32( vj, vfour );
	}
	best = _mm256_cvtsd_f64( cv ); bi = _mm_cvtsi128_si32( ck );

	/* the last 1 to 4 cells: best, bi are MI[j], MPI[j] when cell j reads them */
	for( ; j<=lgth2; j++ )
	{
		double p = prev[j-1], wm = p;
		int ij = 0;
		g = MULADD( fgcp2[j-1], gf1va, best );
		if( g > wm ) { wm = g; ij = -( j - bi ); }
		if( j < lgth2 )
		{
			g = MULADD( ogcp2[j], gf1vapre, p );
			if( g > best ) { best = g; bi = j-1; }
		}
		g = MULADD( fgcp1va, gapfreq2[j], m[j] );
		if( g > wm ) { wm = g; ij = +( i - mp[j] ); }
		g = MULADD( ogcp1va, gapfreq2[j-1], p );
		if( g > m[j] ) { m[j] = g; mp[j] = i-1; }
		cur[j] += wm;
		ijrow[j] = ij;
	}
	*lastmi = best; *lastmpi = bi;
}
#endif

/* MI[] and MPI[] of partA_row_portable, lgth2+2 elements each, kept between calls */
static TLS double *partA_MI = NULL;
static TLS int *partA_MPI = NULL;
static TLS int partA_MIalloc = 0;

static void partA_row_work( int lgth2 )
{
	if( partA_MIalloc < lgth2+2 )
	{
		free( partA_MI );
		free( partA_MPI );
		partA_MIalloc = lgth2+2;
		partA_MI = malloc( sizeof( double ) * partA_MIalloc );
		partA_MPI = malloc( sizeof( int ) * partA_MIalloc );
		if( !partA_MI || !partA_MPI ) ErrorExit( "Cannot allocate memory." );
	}
}

/*
 * One row of the fill: partA_row_avx2 where it is compiled, else partA_row_portable.  A
 * self-check build with the AVX2 kernel computes every row both ways and compares all outputs
 * bit for bit.
 */
static void partA_row( int i, int lgth2, double *prev, double *cur, double *m, int *mp, int *ijrow,
                       double *fgcp2, double *ogcp2, double *gapfreq2,
                       double fgcp1va, double ogcp1va, double gf1va, double gf1vapre, double mi0 )
{
#if defined(MAFFT_AVX2_PATHS) && !defined(MAFFT_AVX512)
	double lastmi;
	int lastmpi;

	if( MAFFT_SELFCHECK && lgth2 > 0 )
	{
		static TLS int gtsel_checked = 0;
		double *MI;
		int *MPI;
		size_t n = (size_t)lgth2 + 1;
		double *rcur = malloc( sizeof( double ) * n );
		double *rm = malloc( sizeof( double ) * n );
		int *rmp = malloc( sizeof( int ) * n );
		int *rij = malloc( sizeof( int ) * n );
		int j;
		if( !rcur || !rm || !rmp || !rij ) ErrorExit( "Cannot allocate check buffer." );
		partA_row_work( lgth2 );
		MI = partA_MI;
		MPI = partA_MPI;
		if( !gtsel_checked )
		{
			partA_gtsel_selfcheck();
			gtsel_checked = 1;
		}
		memcpy( rcur, cur, sizeof( double ) * n );
		memcpy( rm, m, sizeof( double ) * n );
		memcpy( rmp, mp, sizeof( int ) * n );
		memcpy( rij, ijrow, sizeof( int ) * n );
		partA_row_portable( i, lgth2, prev, rcur, rm, rmp, rij, fgcp2, ogcp2, gapfreq2,
		                    fgcp1va, ogcp1va, gf1va, gf1vapre, mi0, MI, MPI );
		partA_row_avx2( i, lgth2, prev, cur, m, mp, ijrow, fgcp2, ogcp2, gapfreq2,
		                fgcp1va, ogcp1va, gf1va, gf1vapre, mi0, &lastmi, &lastmpi );
		for( j=0; j<=lgth2; j++ )
		{
			if( memcmp( &cur[j], &rcur[j], sizeof( double ) ) ||
			    memcmp( &m[j], &rm[j], sizeof( double ) ) ||
			    mp[j] != rmp[j] || ijrow[j] != rij[j] )
				SELFCHECK_FAIL( "row i=%d col j=%d/%d: cur=(%.17g vs %.17g) m=(%.17g vs %.17g) mp=(%d vs %d) ij=(%d vs %d)",
				                i, j, lgth2, cur[j], rcur[j], m[j], rm[j], mp[j], rmp[j], ijrow[j], rij[j] );
		}
		if( memcmp( &lastmi, &MI[lgth2], sizeof( double ) ) || lastmpi != MPI[lgth2] )
			SELFCHECK_FAIL( "row i=%d lgth2=%d: final horizontal state mi=(%.17g vs %.17g) mpi=(%d vs %d)",
			                i, lgth2, lastmi, MI[lgth2], lastmpi, MPI[lgth2] );
		free( rcur ); free( rm ); free( rmp ); free( rij );
		return;
	}
	partA_row_avx2( i, lgth2, prev, cur, m, mp, ijrow, fgcp2, ogcp2, gapfreq2,
	                fgcp1va, ogcp1va, gf1va, gf1vapre, mi0, &lastmi, &lastmpi );
#else
	partA_row_work( lgth2 );
	partA_row_portable( i, lgth2, prev, cur, m, mp, ijrow, fgcp2, ogcp2, gapfreq2,
	                    fgcp1va, ogcp1va, gf1va, gf1vapre, mi0, partA_MI, partA_MPI );
#endif
}

/* Copy n doubles from src to dst; return 1 if any of them has a nonzero bit (is not +0.0). */
static inline int cpmx_copy_nz( double *dst, const double *src, int n )
{
	int q = 0;
	uint64_t any = 0;
#if defined(MAFFT_AVX2_PATHS)
	__m256i acc = _mm256_setzero_si256();
	for( ; q+4<=n; q+=4 )
	{
		__m256i v = _mm256_loadu_si256( (const __m256i *)( src + q ) );
		_mm256_storeu_si256( (__m256i *)( dst + q ), v );
		acc = _mm256_or_si256( acc, v );
	}
	if( !_mm256_testz_si256( acc, acc ) ) any = 1;
#endif
	for( ; q<n; q++ )
	{
		uint64_t bits;
		memcpy( &bits, src + q, sizeof( bits ) );
		dst[q] = src[q];
		any |= bits;
	}
	return( any != 0 );
}

/*
 * The profile of one group for a segment, copied from the profile alignableReagion() left in
 * mafft_ar_cache (cp: nu rows of ar_len columns, row k for letter ub[k]) instead of counted by
 * cpmx_calc_new().  Column q of the segment is column start + gapmap[q] of the sequences that
 * alignableReagion() counted, so cp holds for it the same weights added in the same sequence
 * order, and a letter without a row in cp occurs in no sequence: its row is 0.0.  Stretches of
 * consecutive gapmap[] values are copied as blocks.
 * Returns the mask of the letters whose row is not entirely +0.0.
 */
static uint32_t cpmx_fill_from_ar( double **cpmx, const double *cp, int ar_len, const int *ub, int nu,
                                   int start, const int *gapmap, int lgth )
{
	uint32_t fullmask = 0, amask = 0;
	int k, l, q;
	for( k=0; k<nu; k++ ) fullmask |= ( 1u << ub[k] );
	for( l=0; l<nalphabets; l++ )
		if( !( fullmask & ( 1u << l ) ) ) memset( cpmx[l], 0, sizeof( double ) * (size_t)lgth );
	if( lgth <= 0 ) return( 0u );
	if( gapmap[lgth - 1] == lgth - 1 )
	{
		for( k=0; k<nu; k++ )
		{
			if( cpmx_copy_nz( cpmx[ub[k]], cp + (size_t)k * (size_t)ar_len + start, lgth ) )
				amask |= ( 1u << ub[k] );
		}
	}
	else
	{
		int rs[256], rl[256], ro[256], nr = 0, r; /* run r: rl[r] columns from gapmap value rs[r], at column ro[r] */
		for( q=0; q<lgth; q++ )
		{
			if( nr > 0 && gapmap[q] == rs[nr-1] + rl[nr-1] ) rl[nr-1]++;
			else if( nr < 256 ) { ro[nr] = q; rs[nr] = gapmap[q]; rl[nr] = 1; nr++; }
			else { nr = -1; break; }
		}
		if( nr > 0 )
		{
			for( k=0; k<nu; k++ )
			{
				int nz = 0;
				double *dst = cpmx[ub[k]];
				const double *src = cp + (size_t)k * (size_t)ar_len + start;
				for( r=0; r<nr; r++ ) nz |= cpmx_copy_nz( dst + ro[r], src + rs[r], rl[r] );
				if( nz ) amask |= ( 1u << ub[k] );
			}
		}
		else
		{
			for( k=0; k<nu; k++ )
			{
				uint64_t any = 0;
				double *dst = cpmx[ub[k]];
				const double *src = cp + (size_t)k * (size_t)ar_len + start;
				for( q=0; q<lgth; q++ )
				{
					uint64_t bits;
					double v = src[gapmap[q]];
					memcpy( &bits, &v, sizeof( bits ) );
					dst[q] = v;
					any |= bits;
				}
				if( any ) amask |= ( 1u << ub[k] );
			}
		}
	}
	return( amask );
}

static void cpmx_check_reuse( double **got, char **seq, double *eff, int lgth, int clus )
{
	double **ref = AllocateFloatMtx( nalphabets, lgth + 1 );
	int l;
	cpmx_calc_new( seq, ref, eff, lgth, clus );
	for( l=0; l<nalphabets; l++ )
	{
		if( lgth > 0 && memcmp( got[l], ref[l], sizeof( double ) * (size_t)lgth ) )
			SELFCHECK_FAIL( "profile row %d differs from cpmx_calc_new (lgth=%d clus=%d)", l, lgth, clus );
	}
	FreeFloatMtx( ref );
}

/*
 * The profiles of the two groups for partA__align, as cpmx_calc_new() gives them: copied from
 * mafft_ar_cache when it holds the profiles of these two groups, else counted.
 * *mask1, *mask2: bit l is set unless row l of the profile is known to be entirely +0.0
 * (0 when nalphabets > 32: nothing is known).
 */
static void partA_cpmx( char **seq1, char **seq2, double *eff1, double *eff2, int icyc, int jcyc, int lgth1, int lgth2,
                        int start1, int end1, int start2, int end2, int *gapmap1, int *gapmap2,
                        double **cpmx1, double **cpmx2, uint32_t *mask1, uint32_t *mask2 )
{
	const mafft_ar_profile_cache *ar = &mafft_ar_cache;

	if( ar->armed && ar->valid && ar->nalph == nalphabets && ar->generation == constants_generation &&
	    ar->clus1 == icyc && ar->clus2 == jcyc && ar->eff1 == eff1 && ar->eff2 == eff2 &&
	    gapmap1 && gapmap2 &&
	    start1 >= 0 && end1 < ar->len && start2 >= 0 && end2 < ar->len &&
	    ( lgth1 == 0 || start1 + gapmap1[lgth1 - 1] < ar->len ) &&
	    ( lgth2 == 0 || start2 + gapmap2[lgth2 - 1] < ar->len ) )
	{
		*mask1 = cpmx_fill_from_ar( cpmx1, ar->cp1, ar->len, ar->ub, ar->nu, start1, gapmap1, lgth1 );
		*mask2 = cpmx_fill_from_ar( cpmx2, ar->cp2, ar->len, ar->ub, ar->nu, start2, gapmap2, lgth2 );
		if( MAFFT_SELFCHECK )
		{
			cpmx_check_reuse( cpmx1, seq1, eff1, lgth1, icyc );
			cpmx_check_reuse( cpmx2, seq2, eff2, lgth2, jcyc );
		}
	}
	else
	{
		*mask1 = cpmx_calc_new_mask( seq1, cpmx1, eff1, lgth1, icyc );
		*mask2 = cpmx_calc_new_mask( seq2, cpmx2, eff2, lgth2, jcyc );
	}
}

/*
 * gapcountf() for a group whose profile cpmx is already made: where the profile has a row gb
 * that counts nothing but gaps (mafft_gap_bin_unique), that row is gapcountf()'s result -- for
 * every column the weights of the sequences with a gap there, added in sequence order from
 * 0.0 -- and is copied.
 */
static void partA_gapcountf( double *freq, double **cpmx, char **seq, int nseq, double *eff, int lgth )
{
	int gb = mafft_gap_bin_unique();

	if( gb < 0 )
	{
		gapcountf( freq, seq, nseq, eff, lgth );
		return;
	}
	memcpy( freq, cpmx[gb], sizeof( double ) * (size_t)lgth );
	if( MAFFT_SELFCHECK )
	{
		double *ref = AllocateDoubleVec( lgth + 1 );
		gapcountf( ref, seq, nseq, eff, lgth );
		if( memcmp( freq, ref, sizeof( double ) * (size_t)lgth ) )
			SELFCHECK_FAIL( "gap row of the profile differs from gapcountf (lgth=%d nseq=%d)", lgth, nseq );
		free( ref );
	}
}

/*
 * Match scores of one row for partA__align (match_calc_fast below).  Three forms, each giving
 * match[j] the value match_calc() gives it: starting from 0.0, for every letter l with
 * cpmx2[l][j] != 0, in ascending l, one MULADD of scarr[l] and cpmx2[l][j] (MULADD rounds as the
 * compiler rounds the statement of match_calc(), see mafft_simd.h).  scarr[] comes from
 * scarr_fill_masked() (mltaln9.c), which gives the values of the scarr loop of match_calc().
 *
 * The letter masks (bit l clear: row l of the profile is entirely +0.0, see partA_cpmx) only
 * restrict loops to the rows that can contribute; a mask of 0 means all rows.
 */
static TLS double *mc_scarr = NULL;  /* scarr[] when the alphabet does not fit a local array */
static TLS int mc_scalloc = 0;

static double *mc_scarr_buf( void )
{
	if( mc_scalloc < nalphabets )
	{
		free( mc_scarr );
		mc_scalloc = nalphabets;
		mc_scarr = malloc( sizeof( double ) * (size_t)mc_scalloc );
		if( !mc_scarr ) ErrorExit( "Cannot allocate memory." );
	}
	return( mc_scarr );
}

/* The reference of the self-check: the row as defined above, by plain loops. */
static void mc_check_row( const char *tag, double *got, double **cpmx1, double **cpmx2, int i1, int lgth2 )
{
	double sc_loc[32], *sc = ( nalphabets <= 32 ) ? sc_loc : malloc( sizeof( double ) * (size_t)nalphabets );
	int j, l;
	if( !sc ) ErrorExit( "Cannot allocate check buffer." );
	for( l=0; l<nalphabets; l++ )
	{
		double s = 0.0;
		for( j=0; j<nalphabets; j++ ) s = MULADD( n_dis_consweight_multi[j][l], cpmx1[j][i1], s );
		sc[l] = s;
	}
	for( j=0; j<lgth2; j++ )
	{
		double acc = 0.0;
		for( l=0; l<nalphabets; l++ ) if( cpmx2[l][j] ) acc = MULADD( sc[l], cpmx2[l][j], acc );
		if( memcmp( &got[j], &acc, sizeof( double ) ) )
			SELFCHECK_FAIL( "%s i1=%d, column %d of %d: %.17g, expected %.17g", tag, i1, j, lgth2, got[j], acc );
	}
	if( sc != sc_loc ) free( sc );
}

/*
 * First form: one row without any preparation, for a single row (the first column of the DP
 * matrix) or a profile cpmx1 of very few columns.  The letters are the outer loop and the columns
 * (256 at a time, to stay in the first-level cache) the inner one, so every match[j] still
 * receives its letters in ascending l; a column where cpmx2[l][j] is 0 keeps its value.
 */
static void mc_single_row( double *match, double **cpmx1, double **cpmx2, int i1, int lgth2,
                           uint32_t mask1, uint32_t mask2 )
{
	double sc_loc[32], *sc = ( nalphabets <= 32 ) ? sc_loc : mc_scarr_buf();
	int act[32], nact = 0, a, j0, j;
	double *arow[32];
	if( lgth2 <= 0 ) return;
	scarr_fill_masked( sc, n_dis_consweight_multi, cpmx1, i1, mask1 );
	if( mask2 && nalphabets <= 32 )
	{
		uint32_t m;
		for( m = mask2; m; m &= m - 1 ) { int l = __builtin_ctz( m ); act[nact] = l; arow[nact] = cpmx2[l]; nact++; }
		for( j0=0; j0<lgth2; j0+=256 )
		{
			int je = j0 + 256; if( je > lgth2 ) je = lgth2;
			memset( match + j0, 0, sizeof( double ) * (size_t)( je - j0 ) );
			for( a=0; a<nact; a++ )
			{
				double s = sc[act[a]], *row = arow[a];
				j = j0;
#if defined(MAFFT_AVX2_PATHS)
				{
					__m256d vs = _mm256_set1_pd( s ), z = _mm256_setzero_pd();
					for( ; j+4<=je; j+=4 )
					{
						__m256d v = _mm256_loadu_pd( row + j );
						__m256d nz = _mm256_cmp_pd( v, z, _CMP_NEQ_UQ );
						__m256d acc = _mm256_loadu_pd( match + j );
						__m256d upd = VMULADD4( vs, v, acc );
						_mm256_storeu_pd( match + j, _mm256_blendv_pd( acc, upd, nz ) );
					}
				}
#elif defined(MAFFT_A64)
				{
					float64x2_t vs = vdupq_n_f64( s ), z = vdupq_n_f64( 0.0 );
					for( ; j+2<=je; j+=2 )
					{
						float64x2_t v = vld1q_f64( row + j );
						uint64x2_t eq = vceqq_f64( v, z );
						float64x2_t acc = vld1q_f64( match + j );
						float64x2_t upd = NMULADD( vs, v, acc );
						vst1q_f64( match + j, vbslq_f64( eq, acc, upd ) );
					}
				}
#endif
				for( ; j<je; j++ ) if( row[j] != 0.0 ) match[j] = MULADD( s, row[j], match[j] );
			}
		}
	}
	else
	{
		int l;
		memset( match, 0, sizeof( double ) * (size_t)lgth2 );
		for( l=0; l<nalphabets; l++ )
		{
			double s = sc[l], *row = cpmx2[l];
			for( j=0; j<lgth2; j++ ) if( row[j] != 0.0 ) match[j] = MULADD( s, row[j], match[j] );
		}
	}
	if( MAFFT_SELFCHECK ) mc_check_row( "single row", match, cpmx1, cpmx2, i1, lgth2 );
}

/*
 * Second form: the columns of cpmx2 grouped by their ordered list of nonzero letters (mc_build,
 * once per call), then one row at a time (mc_match).  Within a group every column takes the same
 * scarr[] values in the same order, so a group is a short vector loop that gives each of its
 * columns the chain of MULADDs described above.
 */
static TLS int mc_alloc = 0, mc_ngrp = 0;
static TLS int mc_ready = 0;         /* the groups of this call are built */
static TLS int mc_single = 0;        /* this call uses mc_single_row() */
static TLS int *mc_perm = NULL;      /* column at permuted position */
static TLS int *mc_gstart = NULL;    /* group g occupies positions [gstart[g], gstart[g+1]) */
static TLS int *mc_gcnt = NULL;      /* letters in group g */
static TLS int *mc_glet = NULL;      /* letters of group g at [goff[g], goff[g]+gcnt[g]) */
static TLS int *mc_goff = NULL;
static TLS double *mc_val = NULL;    /* cpmx2 value of the k-th letter of the column at position pos of group g: */
static TLS int *mc_vstart = NULL;    /*   mc_val[mc_vstart[g] + k*gsize + (pos-gstart[g])], gsize columns in g */
/* work space of mc_build(), kept between calls */
static TLS size_t mc_glet_cap = 0, mc_val_cap = 0, mc_key_cap = 0, mc_tmp_cap = 0, mc_tab_cap = 0;
static TLS int *mc_key_buf = NULL, *mc_colgrp_buf = NULL, *mc_keyoff_buf = NULL, *mc_keycnt_buf = NULL;
static TLS int *mc_fill_buf = NULL, *mc_tab_buf = NULL;
static TLS unsigned long long *mc_hash_buf = NULL;
#if defined(MAFFT_AVX512)
static TLS unsigned int *mc_colm_buf = NULL;
static TLS size_t mc_colm_cap = 0;
#endif

#if defined(MAFFT_AVX512)
/*
 * mc_match() by blocks of 8 consecutive columns, without the scatter of the grouped loop.
 * Level k of a block holds, for each of its 8 columns, the k-th nonzero letter of the column (in
 * ascending l) and its cpmx2 value, and a mask of the columns that have a k-th letter.  Each
 * column's match is then the same chain as in mc_match -- from 0.0, one MULADD of scarr[l] and the
 * value per nonzero letter, in ascending l -- with the lanes of shorter columns left untouched
 * by the masked multiply-adds of the later levels.  scarr[] is read from registers (26 <= 32
 * letters).  Built from cpmx_colmask() in mc_build().
 */
#if MAFFT_CONTRACT_FMA
#define VMULADD_MASK( acc, m, a, b ) _mm512_mask3_fmadd_pd( (a), (b), (acc), (m) )
#else
#define VMULADD_MASK( acc, m, a, b ) _mm512_mask_add_pd( (acc), (m), _mm512_mul_pd( (a), (b) ), (acc) )
#endif
static TLS int mcx_ok = 0, mcx_nblk = 0;
static TLS size_t mcx_cap = 0;
static TLS unsigned char *mcx_K = NULL;    /* levels of block b */
static TLS int *mcx_off = NULL;            /* first level of block b, in levels */
static TLS unsigned char *mcx_let = NULL;  /* 8 letters per level */
static TLS unsigned char *mcx_msk = NULL;  /* columns of the level that have a letter there */
static TLS double *mcx_val = NULL;         /* 8 values per level */

static void mcx_build( double **cpmx2, int lgth2, unsigned int *colm )
{
	int b, c, j, k, nlev = 0;
	mcx_ok = 0;
	if( nalphabets > 32 || !colm ) return;
	mcx_nblk = ( lgth2 + 7 ) / 8;
	free( mcx_K ); free( mcx_off );
	mcx_K = malloc( mcx_nblk + 1 );
	mcx_off = malloc( sizeof( int ) * ( mcx_nblk + 1 ) );
	/* on failure mcx_ok stays 0: mc_match's grouped loop */
	if( !mcx_K || !mcx_off ) { free( mcx_K ); free( mcx_off ); mcx_K = NULL; mcx_off = NULL; return; }
	for( b=0; b<mcx_nblk; b++ )
	{
		int kb = 0;
		for( c=0; c<8 && 8*b+c<lgth2; c++ ) { k = __builtin_popcount( colm[8*b+c] ); if( k > kb ) kb = k; }
		mcx_K[b] = (unsigned char)kb; mcx_off[b] = nlev; nlev += kb;
	}
	if( (size_t)nlev + 1 > mcx_cap )
	{
		free( mcx_let ); free( mcx_msk ); free( mcx_val );
		mcx_cap = (size_t)nlev + 1;
		mcx_let = malloc( 8 * mcx_cap ); mcx_msk = malloc( mcx_cap ); mcx_val = malloc( sizeof( double ) * 8 * mcx_cap );
		if( !mcx_let || !mcx_msk || !mcx_val )
		{
			free( mcx_let ); free( mcx_msk ); free( mcx_val );
			mcx_let = mcx_msk = NULL; mcx_val = NULL; mcx_cap = 0;
			return;
		}
	}
	memset( mcx_let, 0, 8 * (size_t)nlev ); memset( mcx_msk, 0, nlev );
	for( b=0; b<mcx_nblk; b++ ) for( c=0; c<8; c++ )
	{
		unsigned int m = ( 8*b+c < lgth2 ) ? colm[8*b+c] : 0;
		j = 8*b + c;
		for( k=0; k<mcx_K[b]; k++ )
		{
			size_t at = (size_t)( mcx_off[b] + k ) * 8 + c;
			if( m )
			{
				int l = __builtin_ctz( m );
				m &= m - 1;
				mcx_let[at] = (unsigned char)l; mcx_val[at] = cpmx2[l][j];
				mcx_msk[mcx_off[b]+k] |= (unsigned char)( 1 << c );
			}
			else mcx_val[at] = 0.0;
		}
	}
	mcx_ok = 1;
}

static void mcx_apply( double *match, double *scarr, int lgth2 )
{
	double sc[32];
	int l, b, k;
	__m512d s0, s1, s2, s3;
	const __m512i sixteen = _mm512_set1_epi64( 16 );
	for( l=0; l<32; l++ ) sc[l] = ( l < nalphabets ) ? scarr[l] : 0.0;
	s0 = _mm512_loadu_pd( sc ); s1 = _mm512_loadu_pd( sc + 8 );
	s2 = _mm512_loadu_pd( sc + 16 ); s3 = _mm512_loadu_pd( sc + 24 );
	for( b=0; b<mcx_nblk; b++ )
	{
		unsigned char *lt = mcx_let + (size_t)mcx_off[b] * 8, *mk = mcx_msk + mcx_off[b];
		double *vv = mcx_val + (size_t)mcx_off[b] * 8;
		__m512d acc = _mm512_setzero_pd();
		for( k=0; k<mcx_K[b]; k++ )
		{
			__m512i idx = _mm512_cvtepu8_epi64( _mm_loadl_epi64( (__m128i *)( lt + 8 * k ) ) );
			__m512d sv = _mm512_mask_blend_pd( _mm512_test_epi64_mask( idx, sixteen ),
			                                   _mm512_permutex2var_pd( s0, idx, s1 ), _mm512_permutex2var_pd( s2, idx, s3 ) );
			acc = VMULADD_MASK( acc, (__mmask8)mk[k], sv, _mm512_loadu_pd( vv + 8 * k ) );
		}
		if( 8*b + 8 <= lgth2 ) _mm512_storeu_pd( match + 8 * b, acc );
		else _mm512_mask_storeu_pd( match + 8 * b, (__mmask8)( ( 1u << ( lgth2 - 8 * b ) ) - 1 ), acc );
	}
}
#endif

static void mc_free_pools( void )
{
	free( mc_perm ); free( mc_gstart ); free( mc_gcnt ); free( mc_goff ); free( mc_vstart );
	free( mc_glet ); free( mc_val ); free( mc_scarr );
	mc_perm = mc_gstart = mc_gcnt = mc_goff = mc_vstart = mc_glet = NULL;
	mc_val = mc_scarr = NULL;
	mc_alloc = 0; mc_scalloc = 0; mc_ready = 0; mc_ngrp = 0;
	free( mc_key_buf ); free( mc_colgrp_buf ); free( mc_keyoff_buf );
	free( mc_keycnt_buf ); free( mc_fill_buf ); free( mc_tab_buf ); free( mc_hash_buf );
	mc_key_buf = mc_colgrp_buf = mc_keyoff_buf = mc_keycnt_buf = mc_fill_buf = mc_tab_buf = NULL;
	mc_hash_buf = NULL;
	mc_glet_cap = mc_val_cap = mc_key_cap = mc_tmp_cap = mc_tab_cap = 0;
#if defined(MAFFT_AVX512)
	free( mc_colm_buf ); mc_colm_buf = NULL; mc_colm_cap = 0;
#endif
}

static void mc_build( double **cpmx2, int lgth2, uint32_t active_mask )
{
	int j, l, g, k, n, cnt, *key, *colgrp, *keyoff, *keycnt, *fill;
	unsigned long long h, *hash;
	int nkey = 0, tabsize, *tab, keylen = 0;
	int act[32], nact = 0;
	double *arow[32];
#if defined(MAFFT_AVX512)
	unsigned int *colm = NULL;
#endif

	mc_ready = 0;
	if( active_mask && nalphabets <= 32 )
	{
		uint32_t m;
		for( m = active_mask; m; m &= m - 1 ) { l = __builtin_ctz( m ); act[nact] = l; arow[nact] = cpmx2[l]; nact++; }
	}
	if( mc_alloc < lgth2 + 2 )
	{
		int na = ( lgth2 + 2 ) + ( ( lgth2 + 2 ) >> 2 );
		free( mc_perm ); free( mc_gstart ); free( mc_gcnt ); free( mc_goff ); free( mc_vstart );
		mc_alloc = na;
		mc_perm = malloc( sizeof( int ) * (size_t)mc_alloc );
		mc_gstart = malloc( sizeof( int ) * (size_t)( mc_alloc + 1 ) );
		mc_gcnt = malloc( sizeof( int ) * (size_t)mc_alloc );
		mc_goff = malloc( sizeof( int ) * (size_t)mc_alloc );
		mc_vstart = malloc( sizeof( int ) * (size_t)mc_alloc );
		if( !mc_perm || !mc_gstart || !mc_gcnt || !mc_goff || !mc_vstart ) goto nomem;
	}
	{
		size_t need_key = (size_t)lgth2 * (size_t)( nact ? nact : nalphabets ) + 1;
		size_t need_tmp = (size_t)lgth2 + 2;
		for( tabsize=64; tabsize < 2*lgth2+2; tabsize*=2 ) ;
		if( mc_key_cap < need_key )
		{
			size_t nc = need_key + ( need_key >> 2 );
			int *p = malloc( sizeof( int ) * nc );
			if( !p ) goto nomem;
			free( mc_key_buf ); mc_key_buf = p; mc_key_cap = nc;
		}
		if( mc_tmp_cap < need_tmp )
		{
			size_t nc = need_tmp + ( need_tmp >> 2 );
			int *cg = malloc( sizeof( int ) * nc );
			int *ko = malloc( sizeof( int ) * nc );
			int *kc = malloc( sizeof( int ) * nc );
			int *fl = malloc( sizeof( int ) * nc );
			unsigned long long *hs = malloc( sizeof( unsigned long long ) * nc );
			if( !cg || !ko || !kc || !fl || !hs ) { free( cg ); free( ko ); free( kc ); free( fl ); free( hs ); goto nomem; }
			free( mc_colgrp_buf ); free( mc_keyoff_buf ); free( mc_keycnt_buf ); free( mc_fill_buf ); free( mc_hash_buf );
			mc_colgrp_buf = cg; mc_keyoff_buf = ko; mc_keycnt_buf = kc; mc_fill_buf = fl; mc_hash_buf = hs;
			mc_tmp_cap = nc;
		}
		if( mc_tab_cap < (size_t)tabsize )
		{
			int *tb = malloc( sizeof( int ) * (size_t)tabsize );
			if( !tb ) goto nomem;
			free( mc_tab_buf ); mc_tab_buf = tb; mc_tab_cap = (size_t)tabsize;
		}
		key = mc_key_buf; colgrp = mc_colgrp_buf; keyoff = mc_keyoff_buf;
		keycnt = mc_keycnt_buf; fill = mc_fill_buf; hash = mc_hash_buf; tab = mc_tab_buf;
	}
	memset( tab, -1, sizeof( int ) * (size_t)tabsize );
#if defined(MAFFT_AVX512)
	if( nalphabets <= 32 )
	{
		if( mc_colm_cap < (size_t)lgth2 + 1 )
		{
			size_t nc = (size_t)lgth2 + 1 + ( (size_t)lgth2 >> 2 );
			unsigned int *p = malloc( sizeof( unsigned int ) * nc );
			if( p ) { free( mc_colm_buf ); mc_colm_buf = p; mc_colm_cap = nc; }
		}
		if( mc_colm_buf ) { colm = mc_colm_buf; cpmx_colmask( cpmx2, nalphabets, lgth2, colm ); }
	}
#endif
	for( j=0; j<lgth2; j++ )
	{
		int *kj = key + keylen, slot;
		cnt = 0; h = 1469598103934665603ULL;
#if defined(MAFFT_AVX512)
		if( colm )
		{
			unsigned int m;
			for( m=colm[j]; m; m&=m-1 )
			{
				l = __builtin_ctz( m );
				kj[cnt++] = l;
				h = ( h ^ (unsigned long long)( l + 1 ) ) * 1099511628211ULL;
			}
		}
		else
#endif
		if( nact )
		{
			int a;
			for( a=0; a<nact; a++ ) if( arow[a][j] )
			{
				l = act[a];
				kj[cnt++] = l;
				h = ( h ^ (unsigned long long)( l + 1 ) ) * 1099511628211ULL;
			}
		}
		else
		{
			for( l=0; l<nalphabets; l++ ) if( cpmx2[l][j] )
			{
				kj[cnt++] = l;
				h = ( h ^ (unsigned long long)( l + 1 ) ) * 1099511628211ULL;
			}
		}
		h = ( h ^ (unsigned long long)cnt ) * 1099511628211ULL;
		slot = (int)( h & (unsigned long long)( tabsize - 1 ) );
		for( ;; slot = ( slot + 1 ) & ( tabsize - 1 ) )
		{
			g = tab[slot];
			if( g < 0 )
			{
				g = nkey++;
				tab[slot] = g;
				keyoff[g] = keylen; keycnt[g] = cnt; hash[g] = h;
				keylen += cnt;
				break;
			}
			if( hash[g] == h && keycnt[g] == cnt && !memcmp( key + keyoff[g], kj, sizeof( int ) * cnt ) ) break;
		}
		colgrp[j] = g;
	}
	mc_ngrp = nkey;
	/* counting sort of columns by group, keeping ascending column order inside a group */
	for( g=0; g<=nkey; g++ ) mc_gstart[g] = 0;
	for( j=0; j<lgth2; j++ ) mc_gstart[colgrp[j]+1]++;
	for( g=0; g<nkey; g++ ) mc_gstart[g+1] += mc_gstart[g];
	for( g=0; g<nkey; g++ ) fill[g] = mc_gstart[g];
	for( j=0; j<lgth2; j++ ) mc_perm[fill[colgrp[j]]++] = j;
	if( mc_glet_cap < (size_t)keylen + 1 )
	{
		size_t nc = (size_t)keylen + 1 + ( (size_t)keylen >> 2 );
		int *p = malloc( sizeof( int ) * nc );
		if( !p ) goto nomem;
		free( mc_glet ); mc_glet = p; mc_glet_cap = nc;
	}
	n = 0;
	for( g=0; g<nkey; g++ )
	{
		int gsize = mc_gstart[g+1] - mc_gstart[g];
		mc_gcnt[g] = keycnt[g];
		mc_goff[g] = keyoff[g];
		for( k=0; k<keycnt[g]; k++ ) mc_glet[keyoff[g]+k] = key[keyoff[g]+k];
		mc_vstart[g] = n;
		n += gsize * keycnt[g];
	}
	if( mc_val_cap < (size_t)n + 1 )
	{
		size_t nc = (size_t)n + 1 + ( (size_t)n >> 2 );
		double *p = malloc( sizeof( double ) * nc );
		if( !p ) goto nomem;
		free( mc_val ); mc_val = p; mc_val_cap = nc;
	}
	for( g=0; g<nkey; g++ )
	{
		int gs = mc_gstart[g], gsize = mc_gstart[g+1] - gs;
		for( k=0; k<mc_gcnt[g]; k++ )
		{
			double *v = mc_val + mc_vstart[g] + (size_t)k * gsize;
			double *row = cpmx2[mc_glet[mc_goff[g]+k]];
			for( n=0; n<gsize; n++ ) v[n] = row[mc_perm[gs+n]];
		}
	}
#if defined(MAFFT_AVX512)
	mcx_build( cpmx2, lgth2, colm );
#endif
	mc_ready = 1;
	return;
nomem: /* out of memory: mc_ready stays 0 and match_calc() is used */
	mc_free_pools();
}

#if defined(MAFFT_AVX2_PATHS) && !defined(MAFFT_AVX512)
/* match[perm[0..3]] = the 4 doubles of value (AVX2 has no scatter) */
static inline void mc_store4( double *match, int *perm, __m256d value )
{
	__m128d lo = _mm256_castpd256_pd128( value ), hi = _mm256_extractf128_pd( value, 1 );
	_mm_store_sd( match + perm[0], lo ); _mm_storeh_pd( match + perm[1], lo );
	_mm_store_sd( match + perm[2], hi ); _mm_storeh_pd( match + perm[3], hi );
}
#endif

/* One row from the groups of mc_build().  mask1: the letter mask of cpmx1 valid for column i1. */
static void mc_match( double *match, double **cpmx1, int i1, int lgth2, uint32_t mask1 )
{
	int g, k, n;
	double sc_loc[32], *scarr = ( nalphabets <= 32 ) ? sc_loc : mc_scarr_buf();
	scarr_fill_masked( scarr, n_dis_consweight_multi, cpmx1, i1, mask1 );
#if defined(MAFFT_AVX512)
	if( mcx_ok ) { mcx_apply( match, scarr, lgth2 ); return; }
#endif
	for( g=0; g<mc_ngrp; g++ )
	{
		int gs = mc_gstart[g], gsize = mc_gstart[g+1] - gs, cnt = mc_gcnt[g];
		int *let = mc_glet + mc_goff[g], *perm = mc_perm + gs;
		double *v = mc_val + mc_vstart[g];
		if( cnt == 0 ) { for( n=0; n<gsize; n++ ) match[perm[n]] = 0.0; continue; }
		n = 0;
		if( cnt == 1 )
		{
			double s0 = scarr[let[0]];
#if defined(MAFFT_AVX512)
			__m512d vs0 = _mm512_set1_pd( s0 ), zero = _mm512_setzero_pd();
			for( ; n+8<=gsize; n+=8 )
				_mm512_i32scatter_pd( match, _mm256_loadu_si256( (__m256i *)( perm + n ) ),
				                      VMULADD( vs0, _mm512_loadu_pd( v + n ), zero ), 8 );
#elif defined(MAFFT_AVX2_PATHS)
			__m256d vs0 = _mm256_set1_pd( s0 ), zero = _mm256_setzero_pd();
			for( ; n+4<=gsize; n+=4 )
				mc_store4( match, perm + n, VMULADD4( vs0, _mm256_loadu_pd( v + n ), zero ) );
#elif defined(MAFFT_A64)
			float64x2_t vs0 = vdupq_n_f64( s0 ), zero = vdupq_n_f64( 0.0 );
			for( ; n+2<=gsize; n+=2 )
			{
				float64x2_t r = NMULADD( vs0, vld1q_f64( v + n ), zero );
				match[perm[n]] = vgetq_lane_f64( r, 0 ); match[perm[n+1]] = vgetq_lane_f64( r, 1 );
			}
#endif
			for( ; n<gsize; n++ ) match[perm[n]] = MULADD( s0, v[n], 0.0 );
		}
		else if( cnt == 2 )
		{
			double s0 = scarr[let[0]], s1 = scarr[let[1]], *v1 = v + gsize;
#if defined(MAFFT_AVX512)
			__m512d vs0 = _mm512_set1_pd( s0 ), vs1 = _mm512_set1_pd( s1 ), zero = _mm512_setzero_pd();
			for( ; n+8<=gsize; n+=8 )
				_mm512_i32scatter_pd( match, _mm256_loadu_si256( (__m256i *)( perm + n ) ),
				                      VMULADD( vs1, _mm512_loadu_pd( v1 + n ), VMULADD( vs0, _mm512_loadu_pd( v + n ), zero ) ), 8 );
#elif defined(MAFFT_AVX2_PATHS)
			__m256d vs0 = _mm256_set1_pd( s0 ), vs1 = _mm256_set1_pd( s1 ), zero = _mm256_setzero_pd();
			for( ; n+4<=gsize; n+=4 )
				mc_store4( match, perm + n,
				           VMULADD4( vs1, _mm256_loadu_pd( v1 + n ), VMULADD4( vs0, _mm256_loadu_pd( v + n ), zero ) ) );
#elif defined(MAFFT_A64)
			float64x2_t vs0 = vdupq_n_f64( s0 ), vs1 = vdupq_n_f64( s1 ), zero = vdupq_n_f64( 0.0 );
			for( ; n+2<=gsize; n+=2 )
			{
				float64x2_t r = NMULADD( vs1, vld1q_f64( v1 + n ), NMULADD( vs0, vld1q_f64( v + n ), zero ) );
				match[perm[n]] = vgetq_lane_f64( r, 0 ); match[perm[n+1]] = vgetq_lane_f64( r, 1 );
			}
#endif
			for( ; n<gsize; n++ ) match[perm[n]] = MULADD( s1, v1[n], MULADD( s0, v[n], 0.0 ) );
		}
		else
		{
#if defined(MAFFT_AVX512)
			for( ; n+8<=gsize; n+=8 )
			{
				__m512d acc = _mm512_setzero_pd();
				for( k=0; k<cnt; k++ )
					acc = VMULADD( _mm512_set1_pd( scarr[let[k]] ), _mm512_loadu_pd( v + (size_t)k*gsize + n ), acc );
				_mm512_i32scatter_pd( match, _mm256_loadu_si256( (__m256i *)( perm + n ) ), acc, 8 );
			}
#elif defined(MAFFT_AVX2_PATHS)
			for( ; n+4<=gsize; n+=4 )
			{
				__m256d acc = _mm256_setzero_pd();
				for( k=0; k<cnt; k++ )
					acc = VMULADD4( _mm256_set1_pd( scarr[let[k]] ), _mm256_loadu_pd( v + (size_t)k*gsize + n ), acc );
				mc_store4( match, perm + n, acc );
			}
#elif defined(MAFFT_A64)
			for( ; n+2<=gsize; n+=2 )
			{
				float64x2_t acc = vdupq_n_f64( 0.0 );
				for( k=0; k<cnt; k++ ) acc = NMULADD( vdupq_n_f64( scarr[let[k]] ), vld1q_f64( v + (size_t)k*gsize + n ), acc );
				match[perm[n]] = vgetq_lane_f64( acc, 0 ); match[perm[n+1]] = vgetq_lane_f64( acc, 1 );
			}
#endif
			for( ; n<gsize; n++ )
			{
				double acc = 0.0;
				for( k=0; k<cnt; k++ ) acc = MULADD( scarr[let[k]], v[(size_t)k*gsize+n], acc );
				match[perm[n]] = acc;
			}
		}
	}
}

/*
 * Third form: reuse of the rows of the second form (mc_match above) within one partA__align
 * call.  A row depends on i1 only through column i1 of cpmx1, so two rows whose cpmx1 columns
 * are equal in every bit are equal in every bit, and the later one is copied from the earlier.
 * mc_rowcache_prepare() numbers the distinct columns of cpmx1 (a hash table finds candidates;
 * equality is decided by comparing the bits of every value) and gives a slot to each column
 * value that occurs more than once, as far as MC_ROWCACHE_BYTES allows.  Row 0 and the row past
 * the end of the profile are never cached.
 */
#define MC_ROWCACHE_BYTES 8388608
static TLS double *mcr_rows = NULL;          /* the cached rows, lgth2 doubles per slot */
static TLS unsigned char *mcr_valid = NULL;  /* slot holds a row */
static TLS int *mcr_ids = NULL;              /* slot of row i1, or -1 */
static TLS int *mcr_rep = NULL, *mcr_cnt = NULL, *mcr_slt = NULL, *mcr_tab = NULL;
static TLS uint64_t *mcr_hsh = NULL;
static TLS size_t mcr_rows_cap = 0, mcr_valid_cap = 0, mcr_ids_cap = 0, mcr_tmp_cap = 0, mcr_tab_cap = 0;
static TLS int mcr_active = 0, mcr_nrow = 0;

static void mc_rowcache_reset( void )
{
	mcr_active = 0;
	mcr_nrow = 0;
}

static void mc_rowcache_clear( void )
{
	mc_rowcache_reset();
	free( mcr_ids ); free( mcr_rows ); free( mcr_valid );
	free( mcr_rep ); free( mcr_cnt ); free( mcr_slt ); free( mcr_tab ); free( mcr_hsh );
	mcr_ids = NULL; mcr_rows = NULL; mcr_valid = NULL;
	mcr_rep = mcr_cnt = mcr_slt = mcr_tab = NULL; mcr_hsh = NULL;
	mcr_rows_cap = mcr_valid_cap = mcr_ids_cap = mcr_tmp_cap = mcr_tab_cap = 0;
}

static void mc_rowcache_prepare( double **profile, int nrow, int width, uint32_t active_mask )
{
	int row, letter, group, ngroup = 0, nslot = 0, ntab = 1, maxslots;
	int nact = 0;
	double *arow[32];
	mc_rowcache_reset();
	/* The byte limit also bounds the index arrays.  After a failed allocation there is no cache
	   and every row is computed. */
	if( nrow < 3 || width < 1 || nalphabets < 1 ||
	    (size_t)nrow > (size_t)MC_ROWCACHE_BYTES / ( 12 * sizeof( int ) ) ||
	    (size_t)width > (size_t)MC_ROWCACHE_BYTES / sizeof( double ) ) return;
	maxslots = (int)( (size_t)MC_ROWCACHE_BYTES / sizeof( double ) / (size_t)width );
	while( ntab < 2*nrow ) ntab *= 2;
	if( mcr_ids_cap < (size_t)nrow )
	{
		size_t nc = (size_t)nrow + ( (size_t)nrow >> 2 );
		int *p = malloc( sizeof( int ) * nc );
		if( !p ) return;
		free( mcr_ids ); mcr_ids = p; mcr_ids_cap = nc;
	}
	if( mcr_tmp_cap < (size_t)nrow )
	{
		size_t nc = (size_t)nrow + ( (size_t)nrow >> 2 );
		int *r = malloc( sizeof( int ) * nc );
		int *c = malloc( sizeof( int ) * nc );
		int *s = malloc( sizeof( int ) * nc );
		uint64_t *h = malloc( sizeof( uint64_t ) * nc );
		if( !r || !c || !s || !h ) { free( r ); free( c ); free( s ); free( h ); return; }
		free( mcr_rep ); free( mcr_cnt ); free( mcr_slt ); free( mcr_hsh );
		mcr_rep = r; mcr_cnt = c; mcr_slt = s; mcr_hsh = h; mcr_tmp_cap = nc;
	}
	if( mcr_tab_cap < (size_t)ntab )
	{
		int *t = malloc( sizeof( int ) * (size_t)ntab );
		if( !t ) return;
		free( mcr_tab ); mcr_tab = t; mcr_tab_cap = (size_t)ntab;
	}
	memset( mcr_cnt, 0, sizeof( int ) * (size_t)nrow );
	memset( mcr_tab, -1, sizeof( int ) * (size_t)ntab );
	if( active_mask && nalphabets <= 32 )
	{
		uint32_t m;
		for( m = active_mask; m; m &= m - 1 ) arow[nact++] = profile[__builtin_ctz( m )];
	}
	mcr_ids[0] = -1;
	for( row=1; row<nrow; row++ )
	{
		uint64_t h = UINT64_C(14695981039346656037);
		int at;
		if( nact )
		{
			for( letter=0; letter<nact; letter++ )
			{
				uint64_t bits;
				memcpy( &bits, &arow[letter][row], sizeof( bits ) );
				h = ( h ^ bits ) * UINT64_C(1099511628211);
			}
		}
		else
		{
			for( letter=0; letter<nalphabets; letter++ )
			{
				uint64_t bits;
				memcpy( &bits, &profile[letter][row], sizeof( bits ) );
				h = ( h ^ bits ) * UINT64_C(1099511628211);
			}
		}
		/* profile values often have zero low mantissa bits: mix the high bits in before
		   indexing a power-of-two table */
		h ^= h >> 33; h *= UINT64_C(0xff51afd7ed558ccd);
		h ^= h >> 33; h *= UINT64_C(0xc4ceb9fe1a85ec53);
		h ^= h >> 33;
		at = (int)( h & (uint64_t)( ntab - 1 ) );
		for( ;; at = ( at + 1 ) & ( ntab - 1 ) )
		{
			group = mcr_tab[at];
			if( group < 0 )
			{
				group = ngroup++;
				mcr_tab[at] = group; mcr_rep[group] = row; mcr_hsh[group] = h;
				break;
			}
			if( mcr_hsh[group] != h ) continue;
			if( nact )
			{
				int rep = mcr_rep[group];
				for( letter=0; letter<nact; letter++ )
					if( memcmp( &arow[letter][row], &arow[letter][rep], sizeof( double ) ) ) break;
				if( letter == nact ) break;
			}
			else
			{
				int rep = mcr_rep[group];
				for( letter=0; letter<nalphabets; letter++ )
					if( memcmp( &profile[letter][row], &profile[letter][rep], sizeof( double ) ) ) break;
				if( letter == nalphabets ) break;
			}
		}
		mcr_ids[row] = group; mcr_cnt[group]++;
	}
	for( group=0; group<ngroup; group++ )
		mcr_slt[group] = mcr_cnt[group] > 1 && nslot < maxslots ? nslot++ : -1;
	if( !nslot ) return;
	{
		size_t need = (size_t)nslot * (size_t)width;
		if( mcr_rows_cap < need )
		{
			size_t maxcap = (size_t)MC_ROWCACHE_BYTES / sizeof( double );
			size_t nc = ( need * sizeof( double ) >= 131072 ) ? maxcap : ( need + ( need >> 2 ) );
			if( nc > maxcap ) nc = maxcap;
			if( nc < need ) nc = need;
			double *p = malloc( sizeof( double ) * nc );
			if( !p ) return;
			free( mcr_rows ); mcr_rows = p; mcr_rows_cap = nc;
		}
		if( mcr_valid_cap < (size_t)nslot )
		{
			size_t nc = (size_t)nslot + ( (size_t)nslot >> 2 );
			unsigned char *v = malloc( nc );
			if( !v ) return;
			free( mcr_valid ); mcr_valid = v; mcr_valid_cap = nc;
		}
	}
	memset( mcr_valid, 0, (size_t)nslot );
	for( row=1; row<nrow; row++ ) mcr_ids[row] = mcr_slt[mcr_ids[row]];
	mcr_active = 1;
	mcr_nrow = nrow;
}

/* mc_match() through the row cache */
static void mc_match_cached( double *match, double **cpmx1, int i1, int lgth2, uint32_t mask1 )
{
	int slot = -1;
	if( mcr_active && i1 > 0 && i1 < mcr_nrow )
	{
		slot = mcr_ids[i1];
		if( slot >= 0 && mcr_valid[slot] )
		{
			memcpy( match, mcr_rows + (size_t)slot * lgth2, sizeof( double ) * (size_t)lgth2 );
			return;
		}
	}
	mc_match( match, cpmx1, i1, lgth2, mask1 );
	if( slot >= 0 )
	{
		memcpy( mcr_rows + (size_t)slot * lgth2, match, sizeof( double ) * (size_t)lgth2 );
		mcr_valid[slot] = 1;
	}
}

/*
 * match_calc() for partA__align, with the lengths lgth1, lgth2 of both profiles and their letter
 * masks.  initialize (row 0) chooses the form for the rows of this call: mc_single_row() when
 * cpmx1 has too few columns to repay a preparation, else mc_build() and the row cache; if
 * mc_build() cannot get memory, match_calc() itself.  A self-check build compares every row with
 * mc_check_row().
 */
static void match_calc_fast( double *match, double **cpmx1, double **cpmx2, int i1, int lgth1, int lgth2,
                             uint32_t mask1, uint32_t mask2, double **doublework, int **intwork, int initialize )
{
	/* column lgth1 of cpmx1 (the row past the end) is not covered by mask1 */
	uint32_t rowmask1 = ( i1 < lgth1 ) ? mask1 : 0u;

	if( initialize )
	{
		mc_rowcache_reset();
		mc_ready = 0;
		mc_single = ( lgth1 <= 4 );
		if( !mc_single ) mc_build( cpmx2, lgth2, mask2 );
	}
	if( mc_single )
	{
		mc_single_row( match, cpmx1, cpmx2, i1, lgth2, rowmask1, mask2 );
	}
	else if( mc_ready )
	{
		mc_match_cached( match, cpmx1, i1, lgth2, rowmask1 );
		if( MAFFT_SELFCHECK ) mc_check_row( "grouped row", match, cpmx1, cpmx2, i1, lgth2 );
		if( initialize ) mc_rowcache_prepare( cpmx1, lgth1, lgth2, mask1 );
	}
	else
	{
		match_calc( match, cpmx1, cpmx2, i1, lgth2, doublework, intwork, initialize );
	}
}

/* free the work space of the functions above (partA__align( NULL, ... )) */
static void partA_free_work( void )
{
	mc_rowcache_clear();
	mc_free_pools();
	free( atcolbuf ); atcolbuf = NULL; atcolalloc = 0;
	free( partA_MI ); partA_MI = NULL;
	free( partA_MPI ); partA_MPI = NULL;
	partA_MIalloc = 0;
}

double partA__align( char **seq1, char **seq2, double *eff1, double *eff2, int icyc, int jcyc, int alloclen, int constraint, double *impmatch, int start1, int end1, int start2, int end2, int *gapmap1, int *gapmap2, char *sgap1, char *sgap2, char *egap1, char *egap2, int *chudanpt, int chudanref, int *chudanres )
/* score no keisan no sai motokaraaru gap no atukai ni mondai ga aru */
{
//	int k;
	register int i, j;
	int lasti, lastj; /* outgap == 0 -> lgth1, outgap == 1 -> lgth1+1 */
	int lgth1, lgth2;
	int resultlen;
	double wm = 0.0;   /* int ?????? */
	double g;
	double *currentw, *previousw;
#if 1
	double *wtmp;
	int *ijppt;
	double *mjpt, *prept, *curpt;
	int *mpjpt;
#endif
	static TLS double mi, *m;
	static TLS int **ijp;
	static TLS int mpi, *mp;
	static TLS double *w1, *w2;
	static TLS double *match;
	static TLS double *initverticalw;    /* kufuu sureba iranai */
	static TLS double *lastverticalw;    /* kufuu sureba iranai */
	static TLS char **mseq1;
	static TLS char **mseq2;
	static TLS char **mseq;
	static TLS double *ogcp1;
	static TLS double *ogcp2;
	static TLS double *fgcp1;
	static TLS double *fgcp2;
	static TLS double **cpmx1;
	static TLS double **cpmx2;
	static TLS double *gapfreq1;
	static TLS double *gapfreq2;
	static TLS int **intwork;
	static TLS double **doublework;
	static TLS int orlgth1 = 0, orlgth2 = 0;
	double fpenalty = (double)penalty;
	double fpenalty_shift = (double)penalty_shift;
#if USE_PENALTY_EX
	double fpenalty_ex = (double)penalty_ex;
#endif
	double *fgcp2pt;
	double *ogcp2pt;
	double fgcp1va;
	double ogcp1va;
	double *gf2pt;
	double *gf2ptpre;
	double gf1va;
	double gf1vapre;
	double headgapfreq1;
	double headgapfreq2;

	int *warpis = NULL;
	int *warpjs = NULL;
	int *warpi = NULL;
	int *warpj = NULL;
	int *prevwarpi = NULL;
	int *prevwarpj = NULL;
	double *wmrecords = NULL;
	double *prevwmrecords = NULL;
	int warpn = 0;
	int warpbase;
	double curm = 0.0;
	double *wmrecordspt, *wmrecords1pt, *prevwmrecordspt;
	int *warpipt, *warpjpt;
	uint32_t mask1 = 0, mask2 = 0;


	if( seq1 == NULL )
	{
		partA_free_work();
		if( orlgth1 )
		{
//			fprintf( stderr, "## Freeing local arrays in A__align\n" );
			orlgth1 = 0;
			orlgth2 = 0;

			part_imp_match_init_strict( NULL, 0, 0, 0, 0, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, 0, NULL, NULL );

			free( mseq1 );
			free( mseq2 );
			FreeFloatVec( w1 );
			FreeFloatVec( w2 );
			FreeFloatVec( match );
			FreeFloatVec( initverticalw );
			FreeFloatVec( lastverticalw );

			FreeFloatVec( m );
			FreeIntVec( mp );

			FreeCharMtx( mseq );

			FreeFloatVec( ogcp1 );
			FreeFloatVec( ogcp2 );
			FreeFloatVec( fgcp1 );
			FreeFloatVec( fgcp2 );


			FreeFloatMtx( cpmx1 );
			FreeFloatMtx( cpmx2 );

			FreeFloatVec( gapfreq1 );
			FreeFloatVec( gapfreq2 );

			FreeFloatMtx( doublework );
			FreeIntMtx( intwork );

		}
		else
		{
//			fprintf( stderr, "## Not allocated\n" );
		}
		return( 0.0 );
	}
//	fprintf( stderr, "IN partA__align\n" );


	lgth1 = strlen( seq1[0] );
	lgth2 = strlen( seq2[0] );
#if 1
//	if( lgth1 == 0 ) fprintf( stderr, "WARNING: lgth1=0 in partA__align\n" );
//	if( lgth2 == 0 ) fprintf( stderr, "WARNING: lgth2=0 in partA__align\n" );

	if( lgth1 == 0 && lgth2 == 0 )
		return( 0.0 );

	if( lgth1 == 0 )
	{
		for( i=0; i<icyc; i++ )
		{
			j = lgth2;
			seq1[i][j] = 0;
			while( j ) seq1[i][--j] = *newgapstr;
//			fprintf( stderr, "seq1[i] = %s\n", seq1[i] );
		}
		return( 0.0 );
	}

	if( lgth2 == 0 )
	{
		for( i=0; i<jcyc; i++ )
		{
			j = lgth1;
			seq2[i][j] = 0;
			while( j ) seq2[i][--j] = *newgapstr;
//			fprintf( stderr, "seq2[i] = %s\n", seq2[i] );
		}
		return( 0.0 );
	}
#endif

	warpbase = lgth1 + lgth2;
	warpis = NULL;
	warpjs = NULL;
	warpn = 0;




	if( trywarp )
	{
		if( outgap == 0 )
		{
			fprintf( stderr, "At present, outgap must be 1.\n" );
			exit( 1 );
		}
		wmrecords = AllocateFloatVec( lgth2+1 );
		warpi = AllocateIntVec( lgth2+1 );
		warpj = AllocateIntVec( lgth2+1 );
		prevwmrecords = AllocateFloatVec( lgth2+1 );
		prevwarpi = AllocateIntVec( lgth2+1 );
		prevwarpj = AllocateIntVec( lgth2+1 );
		for( i=0; i<lgth2+1; i++ ) wmrecords[i] = 0.0;
		for( i=0; i<lgth2+1; i++ ) prevwmrecords[i] = 0.0;
		for( i=0; i<lgth2+1; i++ ) prevwarpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) prevwarpj[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpj[i] = -warpbase;
	}

#if 0
	fprintf( stderr, "eff in SA+++align\n" );
	for( i=0; i<icyc; i++ ) fprintf( stderr, "eff1[%d] = %f\n", i, eff1[i] );
#endif
	if( orlgth1 == 0 )
	{
		mseq1 = AllocateCharMtx( njob, 0 );
		mseq2 = AllocateCharMtx( njob, 0 );
	}




	if( lgth1 > orlgth1 || lgth2 > orlgth2 )
	{
		int ll1, ll2;

		if( orlgth1 > 0 && orlgth2 > 0 )
		{
			FreeFloatVec( w1 );
			FreeFloatVec( w2 );
			FreeFloatVec( match );
			FreeFloatVec( initverticalw );
			FreeFloatVec( lastverticalw );

			FreeFloatVec( m );
			FreeIntVec( mp );

			FreeCharMtx( mseq );

			FreeFloatVec( ogcp1 );
			FreeFloatVec( ogcp2 );
			FreeFloatVec( fgcp1 );
			FreeFloatVec( fgcp2 );


			FreeFloatMtx( cpmx1 );
			FreeFloatMtx( cpmx2 );

			FreeFloatVec( gapfreq1 );
			FreeFloatVec( gapfreq2 );

			FreeFloatMtx( doublework );
			FreeIntMtx( intwork );
		}

		ll1 = MAX( (int)(1.3*lgth1), orlgth1 ) + 100;
		ll2 = MAX( (int)(1.3*lgth2), orlgth2 ) + 100;

#if DEBUG
		fprintf( stderr, "\ntrying to allocate (%d+%d)xn matrices ... ", ll1, ll2 );
#endif

		w1 = AllocateFloatVec( ll2+2 );
		w2 = AllocateFloatVec( ll2+2 );
		match = AllocateFloatVec( ll2+2 );

		initverticalw = AllocateFloatVec( ll1+2 );
		lastverticalw = AllocateFloatVec( ll1+2 );

		m = AllocateFloatVec( ll2+2 );
		mp = AllocateIntVec( ll2+2 );

		mseq = AllocateCharMtx( njob, ll1+ll2 );

		ogcp1 = AllocateFloatVec( ll1+2 );
		ogcp2 = AllocateFloatVec( ll2+2 );
		fgcp1 = AllocateFloatVec( ll1+2 );
		fgcp2 = AllocateFloatVec( ll2+2 );

		cpmx1 = AllocateFloatMtx( nalphabets, ll1+2 );
		cpmx2 = AllocateFloatMtx( nalphabets, ll2+2 );

		gapfreq1 = AllocateFloatVec( ll1+2 );
		gapfreq2 = AllocateFloatVec( ll2+2 );

#if FASTMATCHCALC
		doublework = AllocateFloatMtx( MAX( ll1, ll2 )+2, nalphabets ); 
		intwork = AllocateIntMtx( MAX( ll1, ll2 )+2, nalphabets ); 
#else
		doublework = AllocateFloatMtx( nalphabets, MAX( ll1, ll2 )+2 ); 
		intwork = AllocateIntMtx( nalphabets, MAX( ll1, ll2 )+2 ); 
#endif

#if DEBUG
		fprintf( stderr, "succeeded\n" );
#endif

		orlgth1 = ll1 - 100;
		orlgth2 = ll2 - 100;
	}


	for( i=0; i<icyc; i++ ) mseq1[i] = mseq[i];
	for( j=0; j<jcyc; j++ ) mseq2[j] = mseq[icyc+j];


	if( orlgth1 > commonAlloc1 || orlgth2 > commonAlloc2 )
	{
		int ll1, ll2;

		if( commonAlloc1 && commonAlloc2 )
		{
			FreeIntMtx( commonIP );
		}

		ll1 = MAX( orlgth1, commonAlloc1 );
		ll2 = MAX( orlgth2, commonAlloc2 );

#if DEBUG
		fprintf( stderr, "\n\ntrying to allocate %dx%d matrices ... ", ll1+1, ll2+1 );
#endif

		commonIP = AllocateIntMtx( ll1+10, ll2+10 );

#if DEBUG
		fprintf( stderr, "succeeded\n\n" );
#endif

		commonAlloc1 = ll1;
		commonAlloc2 = ll2;
	}
	ijp = commonIP;

	partA_cpmx( seq1, seq2, eff1, eff2, icyc, jcyc, lgth1, lgth2, start1, end1, start2, end2, gapmap1, gapmap2,
	            cpmx1, cpmx2, &mask1, &mask2 );

	if( sgap1 )
	{
		new_OpenFinalGapCount( ogcp1, fgcp1, icyc, seq1, eff1, lgth1, sgap1, egap1 );
		new_OpenFinalGapCount( ogcp2, fgcp2, jcyc, seq2, eff2, lgth2, sgap2, egap2 );
		outgapcount( &headgapfreq1, icyc, sgap1, eff1 );
		outgapcount( &headgapfreq2, jcyc, sgap2, eff2 );
		outgapcount( gapfreq1+lgth1, icyc, egap1, eff1 );
		outgapcount( gapfreq2+lgth2, jcyc, egap2, eff2 );
	}
	else
	{
		st_OpeningGapCount( ogcp1, icyc, seq1, eff1, lgth1 );
		st_OpeningGapCount( ogcp2, jcyc, seq2, eff2, lgth2 );
		st_FinalGapCount( fgcp1, icyc, seq1, eff1, lgth1 );
		st_FinalGapCount( fgcp2, jcyc, seq2, eff2, lgth2 );
		headgapfreq1 = 0.0;
		headgapfreq2 = 0.0;
		gapfreq1[lgth1] = 0.0;
		gapfreq2[lgth2] = 0.0;
	}

	if( legacygapcost == 0 )
	{
		partA_gapcountf( gapfreq1, cpmx1, seq1, icyc, eff1, lgth1 );
		partA_gapcountf( gapfreq2, cpmx2, seq2, jcyc, eff2, lgth2 );
		for( i=0; i<lgth1+1; i++ ) gapfreq1[i] = 1.0 - gapfreq1[i];
		for( i=0; i<lgth2+1; i++ ) gapfreq2[i] = 1.0 - gapfreq2[i];
		headgapfreq1 = 1.0 - headgapfreq1;
		headgapfreq2 = 1.0 - headgapfreq2;
	}
	else
	{
		for( i=0; i<lgth1+1; i++ ) gapfreq1[i] = 1.0;
		for( i=0; i<lgth2+1; i++ ) gapfreq2[i] = 1.0;
		headgapfreq1 = 1.0;
		headgapfreq2 = 1.0;
	}

	for( i=0; i<lgth1; i++ ) 
	{
		ogcp1[i] = 0.5 * ( 1.0 - ogcp1[i] ) * fpenalty * ( gapfreq1[i] );
		fgcp1[i] = 0.5 * ( 1.0 - fgcp1[i] ) * fpenalty * ( gapfreq1[i] );
	}
	for( i=0; i<lgth2; i++ ) 
	{
		ogcp2[i] = 0.5 * ( 1.0 - ogcp2[i] ) * fpenalty * ( gapfreq2[i] );
		fgcp2[i] = 0.5 * ( 1.0 - fgcp2[i] ) * fpenalty * ( gapfreq2[i] );
	}
#if 0
	for( i=0; i<lgth1; i++ ) 
		fprintf( stderr, "ogcp1[%d]=%f\n", i, ogcp1[i] );
#endif

	currentw = w1;
	previousw = w2;


	mc_single_row( initverticalw, cpmx2, cpmx1, 0, lgth1, mask2, mask1 );
	if( constraint )
		part_imp_match_out_vead_tate_gapmap( initverticalw, gapmap2[0]+start2, lgth1, start1, gapmap1 );


	match_calc_fast( currentw, cpmx1, cpmx2, 0, lgth1, lgth2, mask1, mask2, doublework, intwork, 1 );
	if( constraint )
		part_imp_match_out_vead_gapmap_fast( currentw, gapmap1[0]+start1, lgth2, start2, gapmap2 );
#if 0 // -> tbfast.c
	if( localhom )
		imp_match_calc( currentw, icyc, jcyc, lgth1, lgth2, seq1, seq2, eff1, eff2, localhom, 1, 0 );

#endif

	if( outgap == 1 )
	{
		for( i=1; i<lgth1+1; i++ )
		{
//			initverticalw[i] += ( ogcp1[0] + fgcp1[i-1] ) ;
			initverticalw[i] += ( ogcp1[0] * headgapfreq2 + fgcp1[i-1] * gapfreq2[0] ) ;
#if USE_PENALTY_EX
			tsuika hitsuyou
#endif
		}
		for( j=1; j<lgth2+1; j++ )
		{
//			currentw[j] += ( ogcp2[0] + fgcp2[j-1] ) ;
			currentw[j] += ( ogcp2[0] * headgapfreq1 + fgcp2[j-1] * gapfreq1[0] ) ;
#if USE_PENALTY_EX
			tsuika hitsuyou
#endif
		}
	}
#if OUTGAP0TRY
	else
	{
		for( j=1; j<lgth2+1; j++ )
			currentw[j] -= offset * j / 2.0;
		for( i=1; i<lgth1+1; i++ )
			initverticalw[i] -= offset * i / 2.0;
	}
#endif

	for( j=1; j<lgth2+1; ++j ) 
	{
//		m[j] = currentw[j-1] + ogcp1[1]; mp[j] = 0;
		m[j] = currentw[j-1] + ogcp1[1] * gapfreq2[j-1]; mp[j] = 0;;
	}

	lastverticalw[0] = currentw[lgth2-1];

	if( outgap ) lasti = lgth1+1; else lasti = lgth1;
	lastj = lgth2+1;

#if XXXXXXX
fprintf( stderr, "currentw = \n" );
for( i=0; i<lgth1+1; i++ )
{
	fprintf( stderr, "%5.2f ", currentw[i] );
}
fprintf( stderr, "\n" );
fprintf( stderr, "initverticalw = \n" );
for( i=0; i<lgth2+1; i++ )
{
	fprintf( stderr, "%5.2f ", initverticalw[i] );
}
fprintf( stderr, "\n" );
fprintf( stderr, "fcgp\n" );
for( i=0; i<lgth1; i++ ) 
	fprintf( stderr, "fgcp1[%d]=%f\n", i, ogcp1[i] );
for( i=0; i<lgth2; i++ ) 
	fprintf( stderr, "fgcp2[%d]=%f\n", i, ogcp2[i] );
#endif

	for( i=1; i<lasti; i++ )
	{

#ifdef enablemultithread
//		fprintf( stderr, "chudan = %d, %d\n", *chudanpt, chudanref );
		if( chudanpt && *chudanpt != chudanref ) 
		{
//			fprintf( stderr, "\n\n## CHUUDAN!!! i\n" );
			*chudanres = 1;
			return( -1.0 );
		}
#endif

		wtmp = previousw; 
		previousw = currentw;
		currentw = wtmp;

		previousw[0] = initverticalw[i-1];

		match_calc_fast( currentw, cpmx1, cpmx2, i, lgth1, lgth2, mask1, mask2, doublework, intwork, 0 );
#if 0
fprintf( stderr, "\n" );
fprintf( stderr, "i=%d\n", i );
fprintf( stderr, "currentw before imp = \n" );
for( j=0; j<lgth2; j++ )
{
	fprintf( stderr, "%5.2f ", currentw[j] );
}
fprintf( stderr, "\n" );
#endif
		if( constraint )
		{
//			fprintf( stderr, "Calling imp_match_calc (o) lgth = %d, i = %d\n", lgth1, i );
//			imp_match_out_vead( currentw, i, lgth2 );
			part_imp_match_out_vead_gapmap_fast( currentw, gapmap1[i]+start1, lgth2, start2, gapmap2 );
		}
#if 0
fprintf( stderr, "specificity = 0\n" );
fprintf( stderr, "i=%d\n", i );
fprintf( stderr, "currentw = \n" );
for( j=0; j<lgth2; j++ )
{
	fprintf( stderr, "%5.2f ", currentw[j] );
}
fprintf( stderr, "\n" );
#endif
		currentw[0] = initverticalw[i];


//		mi = previousw[0] + ogcp2[1]; mpi = 0;
		mi = previousw[0] + ogcp2[1] * gapfreq1[i-1]; mpi=0;

		ijppt = ijp[i] + 1;
		mjpt = m + 1;
		prept = previousw;
		curpt = currentw + 1;
		mpjpt = mp + 1;
		fgcp2pt = fgcp2;
		ogcp2pt = ogcp2+1;
		fgcp1va = fgcp1[i-1];
		ogcp1va = ogcp1[i];
		gf1va = gapfreq1[i];
		gf1vapre = gapfreq1[i-1];
		gf2pt = gapfreq2+1;
		gf2ptpre = gapfreq2;

		if( trywarp )
		{
			prevwmrecordspt = prevwmrecords;
			wmrecordspt = wmrecords+1;
			wmrecords1pt = wmrecords;
			warpipt = warpi + 1;
			warpjpt = warpj + 1;
		}

		/* without warp the row is filled by partA_row(), which gives the same values as the loop below */
		if( !trywarp && !USE_PENALTY_EX )
			partA_row( i, lgth2, previousw, currentw, m, mp, ijp[i], fgcp2, ogcp2, gapfreq2,
			           fgcp1va, ogcp1va, gf1va, gf1vapre, mi );
		else
		for( j=1; j<lastj; j++ )
		{
#ifdef xxxenablemultithread
//			fprintf( stderr, "chudan = %d, %d\n", *chudanpt, chudanref );
			if( chudanpt && *chudanpt != chudanref ) 
			{
//				fprintf( stderr, "\n\n## CHUUDAN!!! j\n" );
				*chudanres = 1;
				return( -1.0 );
			}
#endif
			wm = *prept;
			*ijppt = 0;

#if 0
			fprintf( stderr, "%5.0f->", wm );
#endif
//			g = mi + *fgcp2pt * gapfreq1[i];
			if( (g = mi + *fgcp2pt * gf1va) > wm )
			{
				wm = g;
				*ijppt = -( j - mpi );
			}
//			g = *prept + *ogcp2pt * gapfreq1[i-1];
//			if( (g = *prept + *ogcp2pt * gf1vapre) >= mi )
			if( (g = *prept + *ogcp2pt * gf1vapre) > mi ) // 2018/Apr
			{
				mi = g;
				mpi = j-1;
			}
#if USE_PENALTY_EX
			mi += fpenalty_ex;
#endif

//			g = *mjpt + fgcp1va * gapfreq2[j];
			if( (g = *mjpt + fgcp1va * *gf2pt) > wm )
			{
				wm = g;
				*ijppt = +( i - *mpjpt );
			}
//			g = *prept + ogcp1va * gapfreq2[j-1];
//			if( (g = *prept + ogcp1va * *gf2ptpre) >= *mjpt ) 
			if( (g = *prept + ogcp1va * *gf2ptpre) > *mjpt ) // 2018/Apr
			{
				*mjpt = g;
				*mpjpt = i-1;
			}
#if USE_PENALTY_EX
			m[j] += fpenalty_ex;
#endif
			if( trywarp )
			{
#if USE_PENALTY_EX
				if( ( g=*prevwmrecordspt++ + fpenalty_shift + fpenalty_ex * ( i - prevwarpi[j-1] + j - prevwarpj[j-1] ) ) > wm ) // naka ha osokute kamawanai
#else
				if( ( g=*prevwmrecordspt++ + fpenalty_shift ) > wm ) // naka ha osokute kamawanai
#endif
				{
//					fprintf( stderr, "WARP in partA__align\n" );
					if( warpn && prevwarpi[j-1] == warpis[warpn-1] && prevwarpj[j-1] == warpjs[warpn-1] )
					{
						*ijppt = warpbase + warpn - 1;
					}
					else
					{
						*ijppt = warpbase + warpn;
						warpis = realloc( warpis, sizeof(int) * ( warpn+1 ) );
						warpjs = realloc( warpjs, sizeof(int) * ( warpn+1 ) );
						warpis[warpn] = prevwarpi[j-1];
						warpjs[warpn] = prevwarpj[j-1];
						warpn++;
					}
					wm = g;
				}
				curm = *curpt + wm;
				if( *wmrecords1pt > *wmrecordspt )
				{
					*wmrecordspt = *wmrecords1pt;
					*warpipt  = *(warpipt-1);
					*warpjpt  = *(warpjpt-1);
				}
				if( curm > *wmrecordspt )
				{
					*wmrecordspt = curm;
					*warpipt = i;
					*warpjpt = j;
				}
				wmrecordspt++;
				wmrecords1pt++;
				warpipt++;
				warpjpt++;
			}

#if 0
			fprintf( stderr, "%5.0f ", wm );
#endif
			*curpt += wm;
			ijppt++;
			mjpt++;
			prept++;
			mpjpt++;
			curpt++;
			fgcp2pt++;
			ogcp2pt++;
			gf2ptpre++;
			gf2pt++;

		}
		lastverticalw[i] = currentw[lgth2-1];

		if( trywarp )
		{
			fltncpy( prevwmrecords, wmrecords, lastj );
			intncpy( prevwarpi, warpi, lastj );
			intncpy( prevwarpj, warpj, lastj );
		}
	}
	if( trywarp )
	{
//		fprintf( stderr, "wm = %f\n", wm );
//		fprintf( stderr, "warpn = %d\n", warpn );
		free( wmrecords );
		free( prevwmrecords );
		free( warpi );
		free( warpj );
		free( prevwarpi );
		free( prevwarpj );
	}

#if OUTGAP0TRY
	if( !outgap )
	{
		for( j=1; j<lgth2+1; j++ )
			currentw[j] -= offset * ( lgth2 - j ) / 2.0;
		for( i=1; i<lgth1+1; i++ )
			lastverticalw[i] -= offset * ( lgth1 - i  / 2.0);
	}
#endif
		
	/*
	fprintf( stderr, "\n" );
	for( i=0; i<icyc; i++ ) fprintf( stderr,"%s\n", seq1[i] );
	fprintf( stderr, "#####\n" );
	for( j=0; j<jcyc; j++ ) fprintf( stderr,"%s\n", seq2[j] );
	fprintf( stderr, "====>" );
	for( i=0; i<icyc; i++ ) strcpy( mseq1[i], seq1[i] );
	for( j=0; j<jcyc; j++ ) strcpy( mseq2[j], seq2[j] );
	*/
	if( constraint )
	{
		Atracking_localhom_fast( impmatch, currentw, lastverticalw, seq1, seq2, mseq1, mseq2, ijp, icyc, jcyc, start1, end1, start2, end2, gapmap1, gapmap2, warpis, warpjs, warpbase );
	}
	else
		Atracking( currentw, lastverticalw, seq1, seq2, mseq1, mseq2, ijp, icyc, jcyc, warpis, warpjs, warpbase );

	if( warpis ) free( warpis );
	if( warpjs ) free( warpjs );

//	fprintf( stderr, "### impmatch = %f\n", *impmatch );

	resultlen = strlen( mseq1[0] );
	if( alloclen < resultlen || resultlen > N )
	{
		fprintf( stderr, "alloclen=%d, resultlen=%d, N=%d\n", alloclen, resultlen, N );
		ErrorExit( "LENGTH OVER!\n" );
	}


	for( i=0; i<icyc; i++ ) strcpy( seq1[i], mseq1[i] );
	for( j=0; j<jcyc; j++ ) strcpy( seq2[j], mseq2[j] );
	/*
	fprintf( stderr, "\n" );
	for( i=0; i<icyc; i++ ) fprintf( stderr, "%s\n", mseq1[i] );
	fprintf( stderr, "#####\n" );
	for( j=0; j<jcyc; j++ ) fprintf( stderr, "%s\n", mseq2[j] );
	*/


	return( wm );
}

double partA__align_variousdist( int **which, double ***matrices, double **n_dynamicmtx, char **seq1, char **seq2, double *eff1, double *eff2, double **eff1s, double **eff2s, int icyc, int jcyc, int alloclen, int constraint, double *impmatch, int start1, int end1, int start2, int end2, int *gapmap1, int *gapmap2, char *sgap1, char *sgap2, char *egap1, char *egap2, int *chudanpt, int chudanref, int *chudanres )
/* score no keisan no sai motokaraaru gap no atukai ni mondai ga aru */
{
//	int k;
	register int i, j, c;
	int lasti, lastj; /* outgap == 0 -> lgth1, outgap == 1 -> lgth1+1 */
	int lgth1, lgth2;
	int resultlen;
	double wm = 0.0;   /* int ?????? */
	double g;
	double *currentw, *previousw;
#if 1
	double *wtmp;
	int *ijppt;
	double *mjpt, *prept, *curpt;
	int *mpjpt;
#endif
	static TLS double mi, *m;
	static TLS int **ijp;
	static TLS int mpi, *mp;
	static TLS double *w1, *w2;
	static TLS double *match;
	static TLS double *initverticalw;    /* kufuu sureba iranai */
	static TLS double *lastverticalw;    /* kufuu sureba iranai */
	static TLS char **mseq1;
	static TLS char **mseq2;
	static TLS char **mseq;
	static TLS double *ogcp1;
	static TLS double *ogcp2;
	static TLS double *fgcp1;
	static TLS double *fgcp2;
	static TLS double ***cpmx1s;
	static TLS double ***cpmx2s;
	static TLS double *gapfreq1;
	static TLS double *gapfreq2;
	static TLS int ***intwork;
	static TLS double ***doublework;
	static TLS int orlgth1 = 0, orlgth2 = 0;
	double fpenalty = (double)penalty;
	double fpenalty_shift = (double)penalty_shift;
#if USE_PENALTY_EX
	double fpenalty_ex = (double)penalty_ex;
#endif
	double *fgcp2pt;
	double *ogcp2pt;
	double fgcp1va;
	double ogcp1va;
	double *gf2pt;
	double *gf2ptpre;
	double gf1va;
	double gf1vapre;
	double headgapfreq1;
	double headgapfreq2;

	int *warpis = NULL;
	int *warpjs = NULL;
	int *warpi = NULL;
	int *warpj = NULL;
	int *prevwarpi = NULL;
	int *prevwarpj = NULL;
	double *wmrecords = NULL;
	double *prevwmrecords = NULL;
	int warpn = 0;
	int warpbase;
	double curm = 0.0;
	double *wmrecordspt, *wmrecords1pt, *prevwmrecordspt;
	int *warpipt, *warpjpt;
	int *nmask, **masklist1, **masklist2;


	if( seq1 == NULL )
	{
		if( orlgth1 )
		{
//			fprintf( stderr, "## Freeing local arrays in A__align\n" );
			orlgth1 = 0;
			orlgth2 = 0;

			part_imp_match_init_strict( NULL, 0, 0, 0, 0, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, 0, NULL, NULL );

			free( mseq1 );
			free( mseq2 );
			FreeFloatVec( w1 );
			FreeFloatVec( w2 );
			FreeFloatVec( match );
			FreeFloatVec( initverticalw );
			FreeFloatVec( lastverticalw );

			FreeFloatVec( m );
			FreeIntVec( mp );

			FreeCharMtx( mseq );

			FreeFloatVec( ogcp1 );
			FreeFloatVec( ogcp2 );
			FreeFloatVec( fgcp1 );
			FreeFloatVec( fgcp2 );


			FreeFloatCub( cpmx1s );
			FreeFloatCub( cpmx2s );

			FreeFloatVec( gapfreq1 );
			FreeFloatVec( gapfreq2 );

			FreeFloatCub( doublework );
			FreeIntCub( intwork );

		}
		else
		{
//			fprintf( stderr, "## Not allocated\n" );
		}
		return( 0.0 );
	}

	masklist1 = AllocateIntMtx( maxdistclass, 0 );
	masklist2 = AllocateIntMtx( maxdistclass, 0 );
	nmask = calloc( maxdistclass, sizeof( int ) );

	for( c=0; c<maxdistclass; c++ )
	{
		for( i=0; i<icyc; i++ ) for( j=0; j<jcyc; j++ )
		{
			if( eff1s[c][i] * eff2s[c][j] != 0.0 )
			{

				if( c != which[i][j] )
				{
					masklist1[c] = realloc( masklist1[c], sizeof( int ) * (nmask[c]+1) );
					masklist2[c] = realloc( masklist2[c], sizeof( int ) * (nmask[c]+1) );
					masklist1[c][nmask[c]] = i;
					masklist2[c][nmask[c]] = j;
					nmask[c]++;
				}
			}
		}
	}
	for( c=0; c<maxdistclass; c++ ) if( nmask[c] ) break;
	if( c<maxdistclass ) reporterr( "Found a complex grouping. This step may be a bit slow.\n" );

	lgth1 = strlen( seq1[0] );
	lgth2 = strlen( seq2[0] );
#if 1
//	if( lgth1 == 0 ) fprintf( stderr, "WARNING: lgth1=0 in partA__align\n" );
//	if( lgth2 == 0 ) fprintf( stderr, "WARNING: lgth2=0 in partA__align\n" );

	if( lgth1 == 0 && lgth2 == 0 )
		return( 0.0 );

	if( lgth1 == 0 )
	{
		for( i=0; i<icyc; i++ )
		{
			j = lgth2;
			seq1[i][j] = 0;
			while( j ) seq1[i][--j] = *newgapstr;
//			fprintf( stderr, "seq1[i] = %s\n", seq1[i] );
		}
		return( 0.0 );
	}

	if( lgth2 == 0 )
	{
		for( i=0; i<jcyc; i++ )
		{
			j = lgth1;
			seq2[i][j] = 0;
			while( j ) seq2[i][--j] = *newgapstr;
//			fprintf( stderr, "seq2[i] = %s\n", seq2[i] );
		}
		return( 0.0 );
	}
#endif

	warpbase = lgth1 + lgth2;
	warpis = NULL;
	warpjs = NULL;
	warpn = 0;


	if( trywarp )
	{
//		fprintf( stderr, "IN partA__align_variousdist\n" );
		if( outgap == 0 )
		{
			fprintf( stderr, "At present, outgap must be 1 to allow shift.\n" );
			exit( 1 );
		}
		wmrecords = AllocateFloatVec( lgth2+1 );
		warpi = AllocateIntVec( lgth2+1 );
		warpj = AllocateIntVec( lgth2+1 );
		prevwmrecords = AllocateFloatVec( lgth2+1 );
		prevwarpi = AllocateIntVec( lgth2+1 );
		prevwarpj = AllocateIntVec( lgth2+1 );
		for( i=0; i<lgth2+1; i++ ) wmrecords[i] = 0.0;
		for( i=0; i<lgth2+1; i++ ) prevwmrecords[i] = 0.0;
		for( i=0; i<lgth2+1; i++ ) prevwarpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) prevwarpj[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpj[i] = -warpbase;
	}

#if 0
	fprintf( stderr, "eff in SA+++align\n" );
	for( i=0; i<icyc; i++ ) fprintf( stderr, "eff1[%d] = %f\n", i, eff1[i] );
#endif
	if( orlgth1 == 0 )
	{
		mseq1 = AllocateCharMtx( njob, 0 );
		mseq2 = AllocateCharMtx( njob, 0 );
	}




	if( lgth1 > orlgth1 || lgth2 > orlgth2 )
	{
		int ll1, ll2;

		if( orlgth1 > 0 && orlgth2 > 0 )
		{
			FreeFloatVec( w1 );
			FreeFloatVec( w2 );
			FreeFloatVec( match );
			FreeFloatVec( initverticalw );
			FreeFloatVec( lastverticalw );

			FreeFloatVec( m );
			FreeIntVec( mp );

			FreeCharMtx( mseq );

			FreeFloatVec( ogcp1 );
			FreeFloatVec( ogcp2 );
			FreeFloatVec( fgcp1 );
			FreeFloatVec( fgcp2 );


			FreeFloatCub( cpmx1s );
			FreeFloatCub( cpmx2s );

			FreeFloatVec( gapfreq1 );
			FreeFloatVec( gapfreq2 );

			FreeFloatCub( doublework );
			FreeIntCub( intwork );
		}

		ll1 = MAX( (int)(1.3*lgth1), orlgth1 ) + 100;
		ll2 = MAX( (int)(1.3*lgth2), orlgth2 ) + 100;

#if DEBUG
		fprintf( stderr, "\ntrying to allocate (%d+%d)xn matrices ... ", ll1, ll2 );
#endif

		w1 = AllocateFloatVec( ll2+2 );
		w2 = AllocateFloatVec( ll2+2 );
		match = AllocateFloatVec( ll2+2 );

		initverticalw = AllocateFloatVec( ll1+2 );
		lastverticalw = AllocateFloatVec( ll1+2 );

		m = AllocateFloatVec( ll2+2 );
		mp = AllocateIntVec( ll2+2 );

		mseq = AllocateCharMtx( njob, ll1+ll2 );

		ogcp1 = AllocateFloatVec( ll1+2 );
		ogcp2 = AllocateFloatVec( ll2+2 );
		fgcp1 = AllocateFloatVec( ll1+2 );
		fgcp2 = AllocateFloatVec( ll2+2 );

		cpmx1s = AllocateFloatCub( maxdistclass, nalphabets, ll1+2 );
		cpmx2s = AllocateFloatCub( maxdistclass, nalphabets, ll2+2 );

		gapfreq1 = AllocateFloatVec( ll1+2 );
		gapfreq2 = AllocateFloatVec( ll2+2 );

		doublework = AllocateFloatCub( maxdistclass, MAX( ll1, ll2 )+2, nalphabets ); 
		intwork = AllocateIntCub( maxdistclass, MAX( ll1, ll2 )+2, nalphabets ); 

#if DEBUG
		fprintf( stderr, "succeeded\n" );
#endif

		orlgth1 = ll1 - 100;
		orlgth2 = ll2 - 100;
	}


	for( i=0; i<icyc; i++ ) mseq1[i] = mseq[i];
	for( j=0; j<jcyc; j++ ) mseq2[j] = mseq[icyc+j];


	if( orlgth1 > commonAlloc1 || orlgth2 > commonAlloc2 )
	{
		int ll1, ll2;

		if( commonAlloc1 && commonAlloc2 )
		{
			FreeIntMtx( commonIP );
		}

		ll1 = MAX( orlgth1, commonAlloc1 );
		ll2 = MAX( orlgth2, commonAlloc2 );

#if DEBUG
		fprintf( stderr, "\n\ntrying to allocate %dx%d matrices ... ", ll1+1, ll2+1 );
#endif

		commonIP = AllocateIntMtx( ll1+10, ll2+10 );

#if DEBUG
		fprintf( stderr, "succeeded\n\n" );
#endif

		commonAlloc1 = ll1;
		commonAlloc2 = ll2;
	}
	ijp = commonIP;

//	cpmx_calc_new( seq1, cpmx1, eff1, lgth1, icyc );
//	cpmx_calc_new( seq2, cpmx2, eff2, lgth2, jcyc );
	for( c=0; c<maxdistclass; c++ )
	{
		cpmx_calc_new( seq1, cpmx1s[c], eff1s[c], lgth1, icyc );
		cpmx_calc_new( seq2, cpmx2s[c], eff2s[c], lgth2, jcyc );
	}

	if( sgap1 )
	{
		new_OpeningGapCount( ogcp1, icyc, seq1, eff1, lgth1, sgap1 );
		new_OpeningGapCount( ogcp2, jcyc, seq2, eff2, lgth2, sgap2 );
		new_FinalGapCount( fgcp1, icyc, seq1, eff1, lgth1, egap1 );
		new_FinalGapCount( fgcp2, jcyc, seq2, eff2, lgth2, egap2 );
		outgapcount( &headgapfreq1, icyc, sgap1, eff1 );
		outgapcount( &headgapfreq2, jcyc, sgap2, eff2 );
		outgapcount( gapfreq1+lgth1, icyc, egap1, eff1 );
		outgapcount( gapfreq2+lgth2, jcyc, egap2, eff2 );
	}
	else
	{
		st_OpeningGapCount( ogcp1, icyc, seq1, eff1, lgth1 );
		st_OpeningGapCount( ogcp2, jcyc, seq2, eff2, lgth2 );
		st_FinalGapCount( fgcp1, icyc, seq1, eff1, lgth1 );
		st_FinalGapCount( fgcp2, jcyc, seq2, eff2, lgth2 );
		headgapfreq1 = 0.0;
		headgapfreq2 = 0.0;
		gapfreq1[lgth1] = 0.0;
		gapfreq2[lgth2] = 0.0;
	}

	if( legacygapcost == 0 )
	{
		gapcountf( gapfreq1, seq1, icyc, eff1, lgth1 );
		gapcountf( gapfreq2, seq2, jcyc, eff2, lgth2 );
		for( i=0; i<lgth1+1; i++ ) gapfreq1[i] = 1.0 - gapfreq1[i];
		for( i=0; i<lgth2+1; i++ ) gapfreq2[i] = 1.0 - gapfreq2[i];
		headgapfreq1 = 1.0 - headgapfreq1;
		headgapfreq2 = 1.0 - headgapfreq2;
	}
	else
	{
		for( i=0; i<lgth1+1; i++ ) gapfreq1[i] = 1.0;
		for( i=0; i<lgth2+1; i++ ) gapfreq2[i] = 1.0;
		headgapfreq1 = 1.0;
		headgapfreq2 = 1.0;
	}

	for( i=0; i<lgth1; i++ ) 
	{
		ogcp1[i] = 0.5 * ( 1.0 - ogcp1[i] ) * fpenalty * ( gapfreq1[i] );
		fgcp1[i] = 0.5 * ( 1.0 - fgcp1[i] ) * fpenalty * ( gapfreq1[i] );
	}
	for( i=0; i<lgth2; i++ ) 
	{
		ogcp2[i] = 0.5 * ( 1.0 - ogcp2[i] ) * fpenalty * ( gapfreq2[i] );
		fgcp2[i] = 0.5 * ( 1.0 - fgcp2[i] ) * fpenalty * ( gapfreq2[i] );
	}
#if 0
	for( i=0; i<lgth1; i++ ) 
		fprintf( stderr, "ogcp1[%d]=%f\n", i, ogcp1[i] );
#endif

	currentw = w1;
	previousw = w2;


//	match_calc( initverticalw, cpmx2, cpmx1, 0, lgth1, doublework, intwork, 1 );
	fillzero( initverticalw, lgth1 );
	for( c=0; c<maxdistclass; c++ )
	{
		match_calc_add( matrices[c], initverticalw, cpmx2s[c], cpmx1s[c], 0, lgth1, doublework[c], intwork[c], 1 );
		if( nmask[c] ) match_calc_del( which, matrices, initverticalw, jcyc, seq2, eff2, icyc, seq1, eff1, 0, lgth1, c, nmask[c], masklist2[c], masklist1[c] );
	}

	if( constraint )
		part_imp_match_out_vead_tate_gapmap( initverticalw, gapmap2[0]+start2, lgth1, start1, gapmap1 );


//	match_calc( currentw, cpmx1, cpmx2, 0, lgth2, doublework, intwork, 1 );
	fillzero( currentw, lgth2 );
	for( c=0; c<maxdistclass; c++ )
	{
		match_calc_add( matrices[c], currentw, cpmx1s[c], cpmx2s[c], 0, lgth2, doublework[c], intwork[c], 1 );
		if( nmask[c] ) match_calc_del( which, matrices, currentw, icyc, seq1, eff1, jcyc, seq2, eff2, 0, lgth2, c, nmask[c], masklist1[c], masklist2[c] );
	}
	if( constraint )
		part_imp_match_out_vead_gapmap_fast( currentw, gapmap1[0]+start1, lgth2, start2, gapmap2 );
#if 0 // -> tbfast.c, localhom ga hitsuyou
	if( localhom )
		imp_match_calc( currentw, icyc, jcyc, lgth1, lgth2, seq1, seq2, eff1, eff2, localhom, 1, 0 );

#endif

	if( outgap == 1 )
	{
		for( i=1; i<lgth1+1; i++ )
		{
//			initverticalw[i] += ( ogcp1[0] + fgcp1[i-1] ) ;
			initverticalw[i] += ( ogcp1[0] * headgapfreq2 + fgcp1[i-1] * gapfreq2[0] ) ;
#if USE_PENALTY_EX
			tsuika hitsuyou 
#endif
		}
		for( j=1; j<lgth2+1; j++ )
		{
//			currentw[j] += ( ogcp2[0] + fgcp2[j-1] ) ;
			currentw[j] += ( ogcp2[0] * headgapfreq1 + fgcp2[j-1] * gapfreq1[0] ) ;
#if USE_PENALTY_EX
			tsuika hitsuyou 
#endif
		}
	}
#if OUTGAP0TRY
	else
	{
		for( j=1; j<lgth2+1; j++ )
			currentw[j] -= offset * j / 2.0;
		for( i=1; i<lgth1+1; i++ )
			initverticalw[i] -= offset * i / 2.0;
	}
#endif

	for( j=1; j<lgth2+1; ++j ) 
	{
//		m[j] = currentw[j-1] + ogcp1[1]; mp[j] = 0;
		m[j] = currentw[j-1] + ogcp1[1] * gapfreq2[j-1]; mp[j] = 0;;
	}

	lastverticalw[0] = currentw[lgth2-1];

	if( outgap ) lasti = lgth1+1; else lasti = lgth1;
	lastj = lgth2+1;

#if XXXXXXX
fprintf( stderr, "currentw = \n" );
for( i=0; i<lgth1+1; i++ )
{
	fprintf( stderr, "%5.2f ", currentw[i] );
}
fprintf( stderr, "\n" );
fprintf( stderr, "initverticalw = \n" );
for( i=0; i<lgth2+1; i++ )
{
	fprintf( stderr, "%5.2f ", initverticalw[i] );
}
fprintf( stderr, "\n" );
fprintf( stderr, "fcgp\n" );
for( i=0; i<lgth1; i++ ) 
	fprintf( stderr, "fgcp1[%d]=%f\n", i, ogcp1[i] );
for( i=0; i<lgth2; i++ ) 
	fprintf( stderr, "fgcp2[%d]=%f\n", i, ogcp2[i] );
#endif

	for( i=1; i<lasti; i++ )
	{

#ifdef enablemultithread
//		fprintf( stderr, "chudan = %d, %d\n", *chudanpt, chudanref );
		if( chudanpt && *chudanpt != chudanref ) 
		{
//			fprintf( stderr, "\n\n## CHUUDAN!!! i\n" );
			*chudanres = 1;
			if( masklist1 ) freeintmtx( masklist1, maxdistclass ); masklist1 = NULL;
			if( masklist2 ) freeintmtx( masklist2, maxdistclass ); masklist2 = NULL;
			if( nmask ) free( nmask ); nmask = NULL;
			return( -1.0 );
		}
#endif

		wtmp = previousw; 
		previousw = currentw;
		currentw = wtmp;

		previousw[0] = initverticalw[i-1];

//		match_calc( currentw, cpmx1, cpmx2, i, lgth2, doublework, intwork, 0 );
		fillzero( currentw, lgth2 );
		for( c=0; c<maxdistclass; c++ )
		{
			match_calc_add( matrices[c], currentw, cpmx1s[c], cpmx2s[c], i, lgth2, doublework[c], intwork[c], 0 );
			if( nmask[c] ) match_calc_del( which, matrices, currentw, icyc, seq1, eff1, jcyc, seq2, eff2, i, lgth2, c, nmask[c], masklist1[c], masklist2[c] );
		}
#if 0
fprintf( stderr, "\n" );
fprintf( stderr, "i=%d\n", i );
fprintf( stderr, "currentw before imp = \n" );
for( j=0; j<lgth2; j++ )
{
	fprintf( stderr, "%5.2f ", currentw[j] );
}
fprintf( stderr, "\n" );
#endif
		if( constraint )
		{
//			fprintf( stderr, "Calling imp_match_calc (o) lgth = %d, i = %d\n", lgth1, i );
//			imp_match_out_vead( currentw, i, lgth2 );
			part_imp_match_out_vead_gapmap_fast( currentw, gapmap1[i]+start1, lgth2, start2, gapmap2 );
		}
#if 0
fprintf( stderr, "specificity = %f\n", specificityconsideration );
fprintf( stderr, "i=%d\n", i );
fprintf( stderr, "currentw = \n" );
for( j=0; j<lgth2; j++ )
{
	fprintf( stderr, "%5.2f ", currentw[j] );
}
fprintf( stderr, "\n" );
#endif
		currentw[0] = initverticalw[i];


//		mi = previousw[0] + ogcp2[1]; mpi = 0;
		mi = previousw[0] + ogcp2[1] * gapfreq1[i-1]; mpi=0;

		ijppt = ijp[i] + 1;
		mjpt = m + 1;
		prept = previousw;
		curpt = currentw + 1;
		mpjpt = mp + 1;
		fgcp2pt = fgcp2;
		ogcp2pt = ogcp2+1;
		fgcp1va = fgcp1[i-1];
		ogcp1va = ogcp1[i];
		gf1va = gapfreq1[i];
		gf1vapre = gapfreq1[i-1];
		gf2pt = gapfreq2+1;
		gf2ptpre = gapfreq2;

		if( trywarp )
		{
			prevwmrecordspt = prevwmrecords;
			wmrecordspt = wmrecords+1;
			wmrecords1pt = wmrecords;
			warpipt = warpi + 1;
			warpjpt = warpj + 1;
		}

		for( j=1; j<lastj; j++ )
		{
#ifdef xxxenablemultithread
//			fprintf( stderr, "chudan = %d, %d\n", *chudanpt, chudanref );
			if( chudanpt && *chudanpt != chudanref ) 
			{
//				fprintf( stderr, "\n\n## CHUUDAN!!! j\n" );
				*chudanres = 1;
				if( masklist1 ) freeintmtx( masklist1, maxdistclass ); masklist1 = NULL;
				if( masklist2 ) freeintmtx( masklist2, maxdistclass ); masklist2 = NULL;
				if( nmask ) free( nmask ); nmask = NULL;
				return( -1.0 );
			}
#endif
			wm = *prept;
			*ijppt = 0;

#if 0
			fprintf( stderr, "%5.0f->", wm );
#endif
//			g = mi + *fgcp2pt * gapfreq1[i];
			if( (g = mi + *fgcp2pt * gf1va) > wm )
			{
				wm = g;
				*ijppt = -( j - mpi );
			}
//			g = *prept + *ogcp2pt * gapfreq1[i-1];
//			if( (g = *prept + *ogcp2pt * gf1vapre) >= mi )
			if( (g = *prept + *ogcp2pt * gf1vapre) > mi ) // 2018/Apr
			{
				mi = g;
				mpi = j-1;
			}
#if USE_PENALTY_EX
			mi += fpenalty_ex;
#endif

//			g = *mjpt + fgcp1va * gapfreq2[j];
			if( (g = *mjpt + fgcp1va * *gf2pt) > wm )
			{
				wm = g;
				*ijppt = +( i - *mpjpt );
			}
//			g = *prept + ogcp1va * gapfreq2[j-1];
//			if( (g = *prept + ogcp1va * *gf2ptpre) >= *mjpt )
			if( (g = *prept + ogcp1va * *gf2ptpre) > *mjpt ) // 2018/Apr
			{
				*mjpt = g;
				*mpjpt = i-1;
			}
#if USE_PENALTY_EX
			m[j] += fpenalty_ex;
#endif
			if( trywarp )
			{
#if USE_PENALTY_EX
				if( ( g=*prevwmrecordspt++ + fpenalty_shift + fpenalty_ex * ( i - prevwarpi[j-1] + j - prevwarpj[j-1] ) ) > wm ) // naka ha osokute kamawanai
#else
				if( ( g=*prevwmrecordspt++ + fpenalty_shift ) > wm ) // naka ha osokute kamawanai
#endif
				{
					if( warpn && prevwarpi[j-1] == warpis[warpn-1] && prevwarpj[j-1] == warpjs[warpn-1] )
					{
						*ijppt = warpbase + warpn - 1;
					}
					else
					{
						*ijppt = warpbase + warpn;
						warpis = realloc( warpis, sizeof(int) * ( warpn+1 ) );
						warpjs = realloc( warpjs, sizeof(int) * ( warpn+1 ) );
						warpis[warpn] = prevwarpi[j-1];
						warpjs[warpn] = prevwarpj[j-1];
						warpn++;
					}
					wm = g;
				}

				curm = *curpt + wm;
				if( *wmrecords1pt > *wmrecordspt )
				{
					*wmrecordspt = *wmrecords1pt;
					*warpipt  = *(warpipt-1);
					*warpjpt  = *(warpjpt-1);
				}
				if( curm > *wmrecordspt )
				{
					*wmrecordspt = curm;
					*warpipt = i;
					*warpjpt = j;
				}
				wmrecordspt++;
				wmrecords1pt++;
				warpipt++;
				warpjpt++;
			}

#if 0
			fprintf( stderr, "%5.0f ", wm );
#endif
			*curpt += wm;
			ijppt++;
			mjpt++;
			prept++;
			mpjpt++;
			curpt++;
			fgcp2pt++;
			ogcp2pt++;
			gf2ptpre++;
			gf2pt++;

		}
		lastverticalw[i] = currentw[lgth2-1];

		if( trywarp )
		{
			fltncpy( prevwmrecords, wmrecords, lastj );
			intncpy( prevwarpi, warpi, lastj );
			intncpy( prevwarpj, warpj, lastj );
		}
	}
	if( trywarp )
	{
//		fprintf( stderr, "wm = %f\n", wm );
//		fprintf( stderr, "warpn = %d\n", warpn );
		free( wmrecords );
		free( prevwmrecords );
		free( warpi );
		free( warpj );
		free( prevwarpi );
		free( prevwarpj );
	}

#if OUTGAP0TRY
	if( !outgap )
	{
		for( j=1; j<lgth2+1; j++ )
			currentw[j] -= offset * ( lgth2 - j ) / 2.0;
		for( i=1; i<lgth1+1; i++ )
			lastverticalw[i] -= offset * ( lgth1 - i  / 2.0);
	}
#endif
		
	/*
	fprintf( stderr, "\n" );
	for( i=0; i<icyc; i++ ) fprintf( stderr,"%s\n", seq1[i] );
	fprintf( stderr, "#####\n" );
	for( j=0; j<jcyc; j++ ) fprintf( stderr,"%s\n", seq2[j] );
	fprintf( stderr, "====>" );
	for( i=0; i<icyc; i++ ) strcpy( mseq1[i], seq1[i] );
	for( j=0; j<jcyc; j++ ) strcpy( mseq2[j], seq2[j] );
	*/
	if( constraint )
	{
		Atracking_localhom_fast( impmatch, currentw, lastverticalw, seq1, seq2, mseq1, mseq2, ijp, icyc, jcyc, start1, end1, start2, end2, gapmap1, gapmap2, warpis, warpjs, warpbase );
	}
	else
		Atracking( currentw, lastverticalw, seq1, seq2, mseq1, mseq2, ijp, icyc, jcyc, warpis, warpjs, warpbase );

	if( warpis ) free( warpis );
	if( warpjs ) free( warpjs );

//	fprintf( stderr, "### impmatch = %f\n", *impmatch );

	resultlen = strlen( mseq1[0] );
	if( alloclen < resultlen || resultlen > N )
	{
		fprintf( stderr, "alloclen=%d, resultlen=%d, N=%d\n", alloclen, resultlen, N );
		ErrorExit( "LENGTH OVER!\n" );
	}


	for( i=0; i<icyc; i++ ) strcpy( seq1[i], mseq1[i] );
	for( j=0; j<jcyc; j++ ) strcpy( seq2[j], mseq2[j] );
	/*
	fprintf( stderr, "\n" );
	for( i=0; i<icyc; i++ ) fprintf( stderr, "%s\n", mseq1[i] );
	fprintf( stderr, "#####\n" );
	for( j=0; j<jcyc; j++ ) fprintf( stderr, "%s\n", mseq2[j] );
	*/

	if( masklist1 ) freeintmtx( masklist1, maxdistclass ); masklist1 = NULL;
	if( masklist2 ) freeintmtx( masklist2, maxdistclass ); masklist2 = NULL;
	if( nmask ) free( nmask ); nmask = NULL;

	return( wm );
}

/*
 * gpupairs.h: the all-pairs local alignments of pairalign() on a GPU, included only by
 * pairlocalalign.c.  Compiled on macOS (Metal, l11gpu.m) and with make CUDA=1 (l11gpu.cu);
 * in every other build this file defines three macros that leave the code as it is without it.
 *
 * gpupairs_prepare() to gpupairs_free() are the text of v7.526-opt9m.  L11_PAIR_BASE() is what
 * paircache.h calls where it would call L__align11( n_dis_consweight_multi, 0.0, ... ).
 */
#if defined(__APPLE__) || defined(MAFFT_CUDA)
#include "l11gpu.h"
/*
 * GPU precompute for the all-pairs local alignments (alg 'L').  Every pair that pairalign()
 * will pass to L__align11( n_dis_consweight_multi, 0.0, ... ) is aligned up front by
 * l11gpu_align(), which runs the same integer DP as Lfill_int() + Ltracking(); the pair loop
 * then takes the stored result.  Only pairs meeting Lfill_int()'s preconditions are sent;
 * anything else, or anything the GPU did not do, goes through L__align11() as before.
 */
static l11res *gpupairs = NULL;
static int gpun = 0;
/* Host memory of the precompute (pair lists, result tables, aligned strings) above which
   every pair stays on the CPU, as it does without a GPU.  1 GiB: L-INS-i of ~500 ITS
   sequences needs ~300 MiB here, on top of the ~300 MiB stock itself uses, and every
   machine with a usable GPU (8 GB or more) has room for it. */
#define GPUPAIRS_MAXBYTES ( 1024.0 * 1024 * 1024 )

/* The limit above, or MAFFT_GPU_MAXMB (in MiB) when that is set.  Read once per run. */
static double gpupairs_maxbytes( void )
{
	char *e = getenv( "MAFFT_GPU_MAXMB" ), *end;
	double mb;
	if( !e || !*e ) return( GPUPAIRS_MAXBYTES );
	mb = strtod( e, &end );
	if( end == e || *end || !( mb >= 0.0 ) )
	{
		reporterr( "Ignoring MAFFT_GPU_MAXMB=%s (not a number of MiB); using %.0f.\n", e, GPUPAIRS_MAXBYTES / ( 1024 * 1024 ) );
		return( GPUPAIRS_MAXBYTES );
	}
	return( mb * 1024 * 1024 );
}

static size_t gpuidx( int i, int j ) /* i < j */
{
	return( (size_t)i * gpun - (size_t)i * ( i + 1 ) / 2 + ( j - i - 1 ) );
}

static void gpupairs_prepare( int njob, char **seq, int *targetmap, int alloclen )
{
	int code[0x100], chof[0x100], ncode = 0, a, b, i, j, *mtx, *lens, *pi, *pj, np = 0, maxabs = 0, ithr;
	unsigned char used[0x100];
	double **A, v, total = 0.0, maxbytes;

	gpupairs = NULL;
	if( alg != 'L' || use_fft || !store_localhom || nadd || trywarp || getenv( "MAFFT_NOGPU" ) ) return;
	if( njob < 2 || njob > 20000 ) return;
	v = -offset + 0.0 * 600;
	if( v != (double)(int)v ) return;
	ithr = (int)v;

	/* amino_dynamicmtx as L__align11 builds it; every character used must be set there */
	for( a=0; a<0x100; a++ ) { code[a] = -1; chof[a] = 0; used[a] = 0; }
	for( i=0; i<njob; i++ ) for( j=0; seq[i][j]; j++ ) used[(unsigned char)seq[i][j]] = 1;
	for( a=0; a<nalphabets; a++ ) chof[(unsigned char)amino[a]] = 1;
	for( a=0; a<0x100; a++ ) if( used[a] && !chof[a] ) return;
	for( a=0; a<nalphabets; a++ ) for( b=0; b<nalphabets; b++ )
	{
		v = n_dis_consweight_multi[a][b];
		if( v != (double)(int)v ) return;
		if( abs( (int)v ) > maxabs ) maxabs = abs( (int)v );
	}
	A = AllocateDoubleMtx( 0x100, 0x100 );
	for( a=0; a<nalphabets; a++ ) for( b=0; b<nalphabets; b++ )
		A[(int)amino[a]][(int)amino[b]] = (double)n_dis_consweight_multi[a][b];
	for( a=0; a<0x100; a++ ) if( used[a] ) code[a] = ncode++;
	mtx = calloc( ( ncode+1 ) * ( ncode+1 ), sizeof( int ) );
	if( !mtx ) { FreeDoubleMtx( A ); return; } /* out of memory: every pair on the CPU */
	for( a=0; a<0x100; a++ ) if( used[a] ) for( b=0; b<0x100; b++ ) if( used[b] )
	{
		v = A[a][b];
		if( v != (double)(int)v || fabs( v ) > 1e6 ) { FreeDoubleMtx( A ); free( mtx ); return; }
		if( abs( (int)v ) > maxabs ) maxabs = abs( (int)v );
		mtx[code[a]*( ncode+1 )+code[b]] = (int)v;
	}
	FreeDoubleMtx( A );

	/* pi, pj and the gpupairs table hold every pair */
	maxbytes = gpupairs_maxbytes();
	if( (double)njob * ( njob - 1 ) / 2 * ( 2 * sizeof( int ) + sizeof( l11res ) ) > maxbytes ) { free( mtx ); return; }
	lens = malloc( sizeof( int ) * njob );
	pi = malloc( sizeof( int ) * ( (size_t)njob * ( njob - 1 ) / 2 ) );
	pj = malloc( sizeof( int ) * ( (size_t)njob * ( njob - 1 ) / 2 ) );
	if( !lens || !pi || !pj ) { free( pi ); free( pj ); free( lens ); free( mtx ); return; }
	for( i=0; i<njob; i++ ) lens[i] = strlen( seq[i] );
	for( i=0; i<njob-1; i++ ) for( j=i+1; j<njob; j++ )
	{
		if( !lens[i] || !lens[j] ) continue;
		if( !( targetmap[i] != -1 || targetmap[j] != -1 ) ) continue;
		/* Lfill_int's int32 range check (with maxabs over every character in use) */
		if( (double)( maxabs + abs( penalty ) + abs( penalty_ex ) + abs( ithr ) + 1 ) * ( lens[i] + lens[j] + 4 ) * 2.0 > 5.0e8 ) continue;
		if( lens[i] + lens[j] > alloclen || lens[i] + lens[j] > N ) continue;
		total += 2.0 * ( lens[i] + lens[j] + 1 );
		pi[np] = i; pj[np] = j; np++;
	}
	/* plus the results of the pairs sent, and their aligned strings */
	if( np && (double)njob * ( njob - 1 ) / 2 * ( 2 * sizeof( int ) + sizeof( l11res ) ) + (double)np * sizeof( l11res ) + total <= maxbytes )
	{
		l11res *r = calloc( np, sizeof( l11res ) );
		if( r && l11gpu_align( njob, seq, lens, code, ncode, mtx, penalty, penalty_ex, ithr, *newgapstr, np, pi, pj, r ) )
		{
			gpun = njob;
			gpupairs = calloc( (size_t)njob * ( njob - 1 ) / 2, sizeof( l11res ) );
			if( gpupairs )
			{
				size_t x;
				for( x=0; x<(size_t)njob*(njob-1)/2; x++ ) gpupairs[x].status = -1;
				for( a=0; a<np; a++ ) gpupairs[gpuidx( pi[a], pj[a] )] = r[a];
			}
			else
				for( a=0; a<np; a++ ) { free( r[a].s1 ); free( r[a].s2 ); }
		}
		else if( r )
			for( a=0; a<np; a++ ) { free( r[a].s1 ); free( r[a].s2 ); }
		free( r );
	}
	free( pi ); free( pj ); free( lens ); free( mtx );
}

static void gpupairs_free( void )
{
	size_t x;
	if( !gpupairs ) return;
	for( x=0; x<(size_t)gpun*(gpun-1)/2; x++ ) { free( gpupairs[x].s1 ); free( gpupairs[x].s2 ); }
	free( gpupairs );
	gpupairs = NULL;
}

/*
 * L__align11( n_dis_consweight_multi, 0.0, ... ) for the pair (i,j) of pairalign(): the result
 * of gpupairs_prepare() if there is one, the function itself otherwise.  A stored result is
 * used once.  In a MAFFT_SELFCHECK build L__align11() runs as well and every stored result is
 * compared with it (score, offsets and both aligned strings).
 */
static double gpupairs_align( int i, int j, char **mseq1, char **mseq2, int alloclen, int *off1pt, int *off2pt )
{
	if( gpupairs && i < j && j < gpun )
	{
		l11res *r = gpupairs + gpuidx( i, j );
		if( MAFFT_SELFCHECK && r->status != -1 )
		{
			double score = L__align11( n_dis_consweight_multi, 0.0, mseq1, mseq2, alloclen, off1pt, off2pt );
			double stored = r->status == 0 ? (double)r->maxwm : 0.0;
			if( memcmp( &score, &stored, sizeof( double ) )
			 || *off1pt != ( r->status == 0 ? r->off1 : 0 ) || *off2pt != ( r->status == 0 ? r->off2 : 0 )
			 || strcmp( mseq1[0], r->status == 0 ? r->s1 : "" ) || strcmp( mseq2[0], r->status == 0 ? r->s2 : "" ) )
				SELFCHECK_FAIL( "the GPU alignment of pair %d,%d differs from L__align11()", i, j );
			free( r->s1 ); free( r->s2 ); r->s1 = r->s2 = NULL; r->status = -1;
			return( score );
		}
		if( r->status == 0 )
		{
			strcpy( mseq1[0], r->s1 );
			strcpy( mseq2[0], r->s2 );
			*off1pt = r->off1; *off2pt = r->off2;
			free( r->s1 ); free( r->s2 ); r->s1 = r->s2 = NULL; r->status = -1;
			return( (double)r->maxwm );
		}
		if( r->status == 1 )
		{
			strcpy( mseq1[0], "" );
			strcpy( mseq2[0], "" );
			*off1pt = *off2pt = 0;
			fprintf( stderr, "maxwm <- 0.0 \n" );	/* as L__align11() reports an empty alignment */
			r->status = -1;
			return( 0.0 );
		}
	}
	return( L__align11( n_dis_consweight_multi, 0.0, mseq1, mseq2, alloclen, off1pt, off2pt ) );
}
#define L11_PAIR_BASE( i, j, mseq1, mseq2, alloclen, off1pt, off2pt ) \
	gpupairs_align( i, j, mseq1, mseq2, alloclen, off1pt, off2pt )
#else
#define gpupairs_prepare( njob, seq, targetmap, alloclen )
#define gpupairs_free()
#define L11_PAIR_BASE( i, j, mseq1, mseq2, alloclen, off1pt, off2pt ) \
	L__align11( n_dis_consweight_multi, 0.0, mseq1, mseq2, alloclen, off1pt, off2pt )
#endif

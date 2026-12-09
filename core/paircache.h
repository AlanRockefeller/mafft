/*
 * paircache.h: reuse of L__align11() results for identical sequence pairs, included only by
 * pairlocalalign.c.
 *
 * When the input contains identical sequences, pairalign() aligns the same ordered pair of
 * strings many times.  L__align11_pair() below keeps the result of the first such call (score,
 * offsets and the two aligned strings) and copies it for the later ones.
 *
 * Why the result is the same: L__align11( n_dis_consweight_multi, 0.0, ... ) depends only on
 * the two input strings and on the scoring matrix, penalties and alphabet, which do not change
 * during pairalign().  Sequences are put in one group only if strcmp() finds them equal; the
 * hash only finds candidates.  The key is the ordered pair, because the traceback of (A,B) need
 * not mirror that of (B,A).  Everything pairalign() does with the result (distance, localhom,
 * output) still runs for every pair, in the original order.
 *
 * The cache is used for alg == 'L' without use_fft, nadd or trywarp, for at most 10000
 * sequences of which at least two are identical.  The table takes at most 16 MiB and the table
 * plus the stored results at most 64 MiB; when an allocation fails or that limit is reached,
 * the pair is simply aligned again.  Entries do not change once stored, the table is accessed
 * under a mutex, and everything is released at the end of pairalign().
 *
 * Not compiled on macOS, where it has not been run yet; nothing in it is specific to a platform.
 *
 * L11_PAIR_BASE() is L__align11( n_dis_consweight_multi, 0.0, ... ), or its GPU version
 * (gpupairs.h).
 */
#if !defined(__APPLE__)
typedef struct
{
	double score;
	int off1, off2;
	size_t len1, len2;
	char text[];	/* the aligned seq1, a 0 byte, the aligned seq2, a 0 byte */
} paircache_result;

static paircache_result **paircache_table;	/* paircache_nunique x paircache_nunique */
static int *paircache_group;	/* sequence -> group of identical sequences */
static int *paircache_groupsize;
static int paircache_nseq, paircache_nunique;
static size_t paircache_bytes;
#if enablemultithread
static pthread_mutex_t paircache_mutex = PTHREAD_MUTEX_INITIALIZER;
#define PAIRCACHE_LOCK() pthread_mutex_lock( &paircache_mutex )
#define PAIRCACHE_UNLOCK() pthread_mutex_unlock( &paircache_mutex )
#else
#define PAIRCACHE_LOCK() ( (void)0 )
#define PAIRCACHE_UNLOCK() ( (void)0 )
#endif

static void paircache_free( void )
{
	size_t k;

	if( paircache_table )
	{
		for( k=0; k<(size_t)paircache_nunique*paircache_nunique; k++ ) free( paircache_table[k] );
	}
	free( paircache_table );
	free( paircache_group );
	free( paircache_groupsize );
	paircache_table = NULL;
	paircache_group = paircache_groupsize = NULL;
	paircache_nseq = paircache_nunique = 0;
	paircache_bytes = 0;
}

/* Groups the n sequences by content.  Leaves the cache off unless it can be of use. */
static void paircache_prepare( int n, char **seq )
{
	int i, k, u = 0, ntab = 1;
	int *group = NULL, *groupsize = NULL, *first = NULL, *tab = NULL;

	paircache_free();
	if( alg != 'L' || use_fft || nadd || trywarp || n < 2 || n > 10000 ) return;
	while( ntab < 2*n ) ntab *= 2;
	group = malloc( sizeof( int ) * n );
	groupsize = calloc( n, sizeof( int ) );
	first = malloc( sizeof( int ) * n );
	tab = malloc( sizeof( int ) * ntab );
	if( !group || !groupsize || !first || !tab ) goto done;
	for( k=0; k<ntab; k++ ) tab[k] = -1;
	for( i=0; i<n; i++ )
	{
		const unsigned char *p = (const unsigned char *)seq[i];
		uint64_t h = UINT64_C(14695981039346656037);
		while( *p )
		{
			h ^= *p++;
			h *= UINT64_C(1099511628211);
		}
		k = (int)( h & ( ntab-1 ) );
		while( tab[k] >= 0 && strcmp( seq[first[tab[k]]], seq[i] ) ) k = ( k+1 ) & ( ntab-1 );
		if( tab[k] < 0 )
		{
			tab[k] = u;
			first[u++] = i;
		}
		group[i] = tab[k];
		groupsize[group[i]]++;
	}
	if( u == n || (size_t)u*u > ( (size_t)1 << 24 ) / sizeof( paircache_result * ) ) goto done;
	paircache_table = calloc( (size_t)u*u, sizeof( paircache_result * ) );
	if( !paircache_table ) goto done;
	paircache_group = group;
	group = NULL;
	paircache_groupsize = groupsize;
	groupsize = NULL;
	paircache_nseq = n;
	paircache_nunique = u;
	paircache_bytes = (size_t)u*u * sizeof( paircache_result * );
done:
	free( group );
	free( groupsize );
	free( first );
	free( tab );
}

/* The stored result for the pair (i,j), or NULL.  *slot is where paircache_put() may store one,
   or (size_t)-1 when this pair is not cached (neither sequence occurs twice). */
static paircache_result *paircache_get( int i, int j, size_t *slot )
{
	int a, b;
	paircache_result *r;

	*slot = (size_t)-1;
	if( !paircache_table || i < 0 || j < 0 || i >= paircache_nseq || j >= paircache_nseq ) return( NULL );
	a = paircache_group[i];
	b = paircache_group[j];
	if( paircache_groupsize[a] == 1 && paircache_groupsize[b] == 1 ) return( NULL );
	*slot = (size_t)a * paircache_nunique + b;
	PAIRCACHE_LOCK();
	r = paircache_table[*slot];
	PAIRCACHE_UNLOCK();
	return( r );
}

static void paircache_put( size_t slot, double score, int off1, int off2, const char *s1, const char *s2 )
{
	size_t l1, l2, bytes;
	paircache_result *r;

	if( slot == (size_t)-1 ) return;
	l1 = strlen( s1 );
	l2 = strlen( s2 );
	bytes = sizeof( paircache_result ) + l1 + l2 + 2;
	PAIRCACHE_LOCK();
	if( !paircache_table[slot] && bytes <= ( (size_t)64 << 20 ) - paircache_bytes )
	{
		r = malloc( bytes );
		if( r )
		{
			r->score = score;
			r->off1 = off1;
			r->off2 = off2;
			r->len1 = l1;
			r->len2 = l2;
			memcpy( r->text, s1, l1+1 );
			memcpy( r->text+l1+1, s2, l2+1 );
			paircache_table[slot] = r;
			paircache_bytes += bytes;
		}
	}
	PAIRCACHE_UNLOCK();
}

/* L__align11( n_dis_consweight_multi, 0.0, ... ) for the pair (i,j) of pairalign() */
static double L__align11_pair( int i, int j, char **mseq1, char **mseq2, int alloclen, int *off1pt, int *off2pt )
{
	size_t slot;
	paircache_result *r;
	double score;

	r = paircache_get( i, j, &slot );
	if( r && r->len1 <= (size_t)alloclen && r->len2 <= (size_t)alloclen )
	{
		if( MAFFT_SELFCHECK )
		{
			score = L11_PAIR_BASE( i, j, mseq1, mseq2, alloclen, off1pt, off2pt );
			if( memcmp( &score, &r->score, sizeof( double ) ) || *off1pt != r->off1 || *off2pt != r->off2
			 || strcmp( mseq1[0], r->text ) || strcmp( mseq2[0], r->text+r->len1+1 ) )
				SELFCHECK_FAIL( "the stored alignment of pair %d,%d differs from a new one", i, j );
		}
		else if( !r->len1 && !r->len2 )
		{
			fprintf( stderr, "maxwm <- 0.0 \n" );	/* as L__align11() reports an empty alignment */
		}
		memcpy( mseq1[0], r->text, r->len1+1 );
		memcpy( mseq2[0], r->text+r->len1+1, r->len2+1 );
		*off1pt = r->off1;
		*off2pt = r->off2;
		return( r->score );
	}
	score = L11_PAIR_BASE( i, j, mseq1, mseq2, alloclen, off1pt, off2pt );
	paircache_put( slot, score, *off1pt, *off2pt, mseq1[0], mseq2[0] );
	return( score );
}
#else
static void paircache_prepare( int n, char **seq )
{
}
static void paircache_free( void )
{
}
static double L__align11_pair( int i, int j, char **mseq1, char **mseq2, int alloclen, int *off1pt, int *off2pt )
{
	return( L11_PAIR_BASE( i, j, mseq1, mseq2, alloclen, off1pt, off2pt ) );
}
#endif

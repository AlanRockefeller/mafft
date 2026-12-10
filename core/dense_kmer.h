/*
 * Number of six-mers shared by two DNA sequences, for the all-pairs distance matrix in
 * disttbfast.c.
 *
 * commonsextet_p( table_i, pointt[j] ) returns the sum over all six-mers of
 * min( count in sequence i, count in sequence j ), using a histogram that is filled and
 * cleared again for every pair.  Here the histogram of every sequence is built once, as
 * DENSEKMER_WIDTH (= 4^6) byte counts, and the sum of the byte-wise minima of two
 * histograms is taken with AVX2.  The result is the same integer.
 *
 * Used only for DNA, tuplesize 6, 2 to 4096 sequences (at most 16 MB), and only if every
 * count fits in a byte.  Otherwise densekmer_prepare() returns no rows, and the caller
 * uses commonsextet_p() as before.
 */
struct densekmer
{
	void *allocation;
	unsigned char *rows;  /* rows + i * DENSEKMER_WIDTH: counts of sequence i, 32-byte aligned; NULL if unused */
};

#ifdef MAFFT_AVX2
#define DENSEKMER_WIDTH 4096

static struct densekmer densekmer_prepare( int **pointt, int nseq, int tablesize, int tuplesize, int dna )
{
	struct densekmer dense = { NULL, NULL };
	unsigned char *rows;
	unsigned char *row;
	int *pt;
	int point;
	int i;

	if( !dna || tuplesize != 6 || tablesize != DENSEKMER_WIDTH || nseq < 2 || nseq > 4096 )
		return( dense );
	dense.allocation = calloc( (size_t)nseq * DENSEKMER_WIDTH + 31, 1 );
	if( !dense.allocation )
		return( dense );
	rows = (unsigned char *)( ( (uintptr_t)dense.allocation + 31 ) & ~(uintptr_t)31 );
	for( i=0; i<nseq; i++ )
	{
		row = rows + (size_t)i * DENSEKMER_WIDTH;
		pt = pointt[i];
		while( ( point = *pt++ ) != END_OF_VEC )
		{
			if( point < 0 || point >= DENSEKMER_WIDTH || row[point] == 255 )
			{
				free( dense.allocation );
				dense.allocation = NULL;
				return( dense );
			}
			row[point]++;
		}
	}
	dense.rows = rows;
	return( dense );
}

static void densekmer_free( struct densekmer *dense )
{
	free( dense->allocation );
	dense->allocation = NULL;
	dense->rows = NULL;
}

/* Sum of min( a[k], b[k] ) over the DENSEKMER_WIDTH counts of two rows. */
static int densekmer_common( const unsigned char *a, const unsigned char *b )
{
	int k;
	__m256i va, vb;
	__m256i sum = _mm256_setzero_si256();
	__m256i zero = _mm256_setzero_si256();
	uint64_t part[4];

	for( k=0; k<DENSEKMER_WIDTH; k+=32 )
	{
		va = _mm256_load_si256( (const __m256i *)( a + k ) );
		vb = _mm256_load_si256( (const __m256i *)( b + k ) );
		sum = _mm256_add_epi64( sum, _mm256_sad_epu8( _mm256_min_epu8( va, vb ), zero ) );
	}
	_mm256_storeu_si256( (__m256i *)part, sum );
	/* at most 4096 * 255, so it fits in an int */
	return( (int)( part[0] + part[1] + part[2] + part[3] ) );
}

#else

static struct densekmer densekmer_prepare( int **pointt, int nseq, int tablesize, int tuplesize, int dna )
{
	struct densekmer dense = { NULL, NULL };
	return( dense );
}

static void densekmer_free( struct densekmer *dense )
{
}

#endif

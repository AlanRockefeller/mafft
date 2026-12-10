/*
 * rawrowcache.h: reuse of match-score rows inside one call of A__align (Salignmm.c).
 *
 * Row i of the match scores (match_calc) is a function of column i of the first profile, the
 * second profile and the scoring matrix only.  The last two are fixed during a call, so two
 * columns of the first profile that are equal in every bit give rows that are equal in every bit.
 * Profiles of similar sequences have many equal columns.
 *
 * mafft_rowcache_prepare() groups the columns of the first profile: a hash of the column finds
 * candidates, and a column joins a group only if all its doubles have the same bit patterns as the
 * group's first column (memcmp, so +0.0 and -0.0 are different and the hash decides nothing).
 * Each group with more than one column gets a slot, as long as the slots fit in the byte budget.
 * The caller then asks for the slot of a row (mafft_rowcache_slot), copies the cached row if the
 * slot is filled (mafft_rowcache_load) and otherwise computes the row as usual and stores it
 * (mafft_rowcache_store).
 *
 * Only the raw match scores are cached.  Whatever the caller adds to a row afterwards (the
 * importance values, the dynamic programming) is done on its own copy, as without the cache.
 * A column without a slot, or any failed allocation, just means that the row is computed.
 */
#ifndef MAFFT_RAW_ROWCACHE_H
#define MAFFT_RAW_ROWCACHE_H
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

typedef struct
{
	double *rows;                        /* slots x width cached rows */
	unsigned char *valid;                /* valid[slot] != 0: the slot holds a row */
	int *ids;                            /* ids[row]: the slot of this row, or -1 */
	int *rep, *counts, *slotmap, *table; /* work arrays of mafft_rowcache_prepare() */
	uint64_t *hashes;
	size_t rows_cap, valid_cap, ids_cap, tmp_cap, tab_cap;
	int active;
	int nrow, width, slots;
} mafft_rowcache;

/* No row has a slot until the next mafft_rowcache_prepare().  The buffers are kept. */
static void mafft_rowcache_reset( mafft_rowcache *cache )
{
	cache->active = 0;
	cache->nrow = cache->width = cache->slots = 0;
}

static void mafft_rowcache_clear( mafft_rowcache *cache )
{
	free( cache->ids );
	free( cache->rows );
	free( cache->valid );
	free( cache->rep );
	free( cache->counts );
	free( cache->slotmap );
	free( cache->table );
	free( cache->hashes );
	memset( cache, 0, sizeof( *cache ) );
}

/*
 * Group columns 1 .. nrow-1 of profile[0 .. alphabet-1][] (column 0 is never cached) for rows of
 * width doubles, using at most budget bytes for the rows.
 *
 * active_mask, when not 0, has bit l set for every letter l whose profile[l][0 .. nrow-1] is not
 * entirely +0.0 (cpmx_active_mask).  The other letters are +0.0 in every column, so comparing
 * only the letters of the mask compares the whole column.
 */
static void mafft_rowcache_prepare( mafft_rowcache *cache, double **profile, int nrow, int width, int alphabet,
                                    uint32_t active_mask, size_t budget )
{
	int row, letter, group, ngroup = 0, nslot = 0, ntab = 1, maxslots;
	int nact = 0;
	double *arow[32];

	mafft_rowcache_reset( cache );
	/* the limits also keep the index arithmetic below within int and size_t */
	if( sizeof( double ) != sizeof( uint64_t ) || nrow < 3 || nrow > INT_MAX/4 || width < 1 || alphabet < 1 ||
	    (size_t)nrow > budget / ( 12 * sizeof( int ) ) ||
	    (size_t)width > budget / sizeof( double ) ) return;
	if( budget / sizeof( double ) / (size_t)width > (size_t)nrow )
		maxslots = nrow;
	else
		maxslots = (int)( budget / sizeof( double ) / (size_t)width );
	while( ntab < 2*nrow ) ntab *= 2;

	if( cache->ids_cap < (size_t)nrow )
	{
		size_t nc = (size_t)nrow + ( (size_t)nrow >> 2 );
		int *p = malloc( sizeof( int ) * nc );
		if( !p ) return;
		free( cache->ids );
		cache->ids = p;
		cache->ids_cap = nc;
	}
	if( cache->tmp_cap < (size_t)nrow )
	{
		size_t nc = (size_t)nrow + ( (size_t)nrow >> 2 );
		int *r = malloc( sizeof( int ) * nc );
		int *c = malloc( sizeof( int ) * nc );
		int *s = malloc( sizeof( int ) * nc );
		uint64_t *h = malloc( sizeof( uint64_t ) * nc );
		if( !r || !c || !s || !h )
		{
			free( r );
			free( c );
			free( s );
			free( h );
			return;
		}
		free( cache->rep );
		free( cache->counts );
		free( cache->slotmap );
		free( cache->hashes );
		cache->rep = r;
		cache->counts = c;
		cache->slotmap = s;
		cache->hashes = h;
		cache->tmp_cap = nc;
	}
	if( cache->tab_cap < (size_t)ntab )
	{
		int *t = malloc( sizeof( int ) * (size_t)ntab );
		if( !t ) return;
		free( cache->table );
		cache->table = t;
		cache->tab_cap = (size_t)ntab;
	}
	memset( cache->counts, 0, sizeof( int ) * (size_t)nrow );
	memset( cache->table, -1, sizeof( int ) * (size_t)ntab );

	if( active_mask && alphabet <= 32 )
	{
		uint32_t m;
		for( m=active_mask; m; m&=m-1 ) arow[nact++] = profile[__builtin_ctz( m )];
	}
	cache->ids[0] = -1;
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
			for( letter=0; letter<alphabet; letter++ )
			{
				uint64_t bits;
				memcpy( &bits, &profile[letter][row], sizeof( bits ) );
				h = ( h ^ bits ) * UINT64_C(1099511628211);
			}
		}
		/* profile values often differ only in their high bits; spread them over the table index */
		h ^= h >> 33;
		h *= UINT64_C(0xff51afd7ed558ccd);
		h ^= h >> 33;
		h *= UINT64_C(0xc4ceb9fe1a85ec53);
		h ^= h >> 33;
		at = (int)( h & (uint64_t)( ntab-1 ) );
		for( ;; at=(at+1)&(ntab-1) )
		{
			group = cache->table[at];
			if( group < 0 )
			{
				group = ngroup++;
				cache->table[at] = group;
				cache->rep[group] = row;
				cache->hashes[group] = h;
				break;
			}
			if( cache->hashes[group] != h ) continue;
			if( nact )
			{
				int rep = cache->rep[group];
				for( letter=0; letter<nact; letter++ )
					if( memcmp( &arow[letter][row], &arow[letter][rep], sizeof( double ) ) ) break;
				if( letter == nact ) break;
			}
			else
			{
				int rep = cache->rep[group];
				for( letter=0; letter<alphabet; letter++ )
					if( memcmp( &profile[letter][row], &profile[letter][rep], sizeof( double ) ) ) break;
				if( letter == alphabet ) break;
			}
		}
		cache->ids[row] = group;
		cache->counts[group]++;
	}
	for( group=0; group<ngroup; group++ )
		cache->slotmap[group] = ( cache->counts[group] > 1 && nslot < maxslots ) ? nslot++ : -1;
	if( !nslot ) return;

	{
		size_t need = (size_t)nslot * (size_t)width;
		if( cache->rows_cap < need )
		{
			size_t maxcap = budget / sizeof( double );
			size_t nc = ( need * sizeof( double ) >= 131072 ) ? maxcap : ( need + ( need >> 2 ) );
			double *p;
			if( nc > maxcap ) nc = maxcap;
			if( nc < need ) nc = need;
			p = malloc( sizeof( double ) * nc );
			if( !p ) return;
			free( cache->rows );
			cache->rows = p;
			cache->rows_cap = nc;
		}
		if( cache->valid_cap < (size_t)nslot )
		{
			size_t nc = (size_t)nslot + ( (size_t)nslot >> 2 );
			unsigned char *v = malloc( nc );
			if( !v ) return;
			free( cache->valid );
			cache->valid = v;
			cache->valid_cap = nc;
		}
	}
	memset( cache->valid, 0, (size_t)nslot );
	for( row=1; row<nrow; row++ ) cache->ids[row] = cache->slotmap[cache->ids[row]];
	cache->active = 1;
	cache->nrow = nrow;
	cache->width = width;
	cache->slots = nslot;
}

/* The slot of a row, or -1 if the row has none. */
static int mafft_rowcache_slot( mafft_rowcache *cache, int row )
{
	if( !cache->active || row <= 0 || row >= cache->nrow ) return( -1 );
	return( cache->ids[row] );
}

/* Copies the row stored in slot to out and returns 1, or returns 0 if nothing is stored. */
static int mafft_rowcache_load( mafft_rowcache *cache, int slot, double *out )
{
	if( slot < 0 || !cache->valid[slot] ) return( 0 );
	memcpy( out, cache->rows + (size_t)slot * cache->width, sizeof( double ) * (size_t)cache->width );
	return( 1 );
}

static void mafft_rowcache_store( mafft_rowcache *cache, int slot, double *row )
{
	if( slot < 0 ) return;
	memcpy( cache->rows + (size_t)slot * cache->width, row, sizeof( double ) * (size_t)cache->width );
	cache->valid[slot] = 1;
}
#endif

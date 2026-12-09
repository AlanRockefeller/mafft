/*
 * l11gpu_stub.c: a stand-in for l11gpu_align() (l11gpu.h) that needs no GPU.  Test code, not
 * part of any release: stub-test.sh copies it into a build tree.
 *
 * It answers every pair by calling L__align11() itself, so it says nothing about the Metal and
 * CUDA kernels.  What it exercises is everything around them in gpupairs.h: which pairs are
 * sent, the table of results, the lookup in the pair loop (with the pair cache and with
 * threads), the release of the strings, and the comparison of a MAFFT_SELFCHECK build.
 *
 * -DL11GPU_STUB_POISON adds 1 to every score, to show that a wrong result is noticed.
 */
#include "mltaln.h"
#include "l11gpu.h"

int l11gpu_align( int nseq, char **seqs, const int *lens, const int *code, int ncode, const int *mtx,
                  int pen, int ext, int thr, char gapc,
                  int npairs, const int *pi, const int *pj, l11res *out )
{
	int k, maxlen = 0, len, off1, off2;
	char **s1, **s2;
	double score;

	for( k=0; k<nseq; k++ ) if( lens[k] > maxlen ) maxlen = lens[k];
	len = 2 * maxlen + 16;
	s1 = AllocateCharMtx( 1, len );
	s2 = AllocateCharMtx( 1, len );
	for( k=0; k<npairs; k++ )
	{
		strcpy( s1[0], seqs[pi[k]] );
		strcpy( s2[0], seqs[pj[k]] );
		score = L__align11( n_dis_consweight_multi, 0.0, s1, s2, len, &off1, &off2 );
		if( score != (double)(int)score ) { out[k].status = -1; continue; }
		if( !s1[0][0] && !s2[0][0] && score == 0.0 ) { out[k].status = 1; continue; }
		out[k].status = 0;
		out[k].maxwm = (int)score;
#ifdef L11GPU_STUB_POISON
		out[k].maxwm += 1;
#endif
		out[k].off1 = off1; out[k].off2 = off2;
		out[k].s1 = strdup( s1[0] );
		out[k].s2 = strdup( s2[0] );
	}
	FreeCharMtx( s1 );
	FreeCharMtx( s2 );
	fprintf( stderr, "l11gpu stub: %d pairs\n", npairs );
	return( 1 );
}

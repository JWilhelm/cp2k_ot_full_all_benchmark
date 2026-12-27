/* save_matrix.c: LD_PRELOAD library, writes the matrix of every PDSYEVD call (one rank) to a file before the call */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
typedef void (*fn)(char*,char*,int*,double*,int*,int*,int*,double*,double*,int*,int*,int*,double*,int*,int*,int*,int*,size_t,size_t);
void pdsyevd_(char*jz,char*ul,int*n,double*a,int*ia,int*ja,int*da,double*w,double*z,int*iz,int*jzz,int*dz,double*wk,int*lw,int*iw,int*liw,int*info,size_t l1,size_t l2){
  static int c=0; fn f=(fn)dlsym(RTLD_NEXT,"pdsyevd_"); int q=(*lw==-1||*liw==-1); long nn=*n, ld=da[8], bad=0; double mx=0;
  if(!q){ c++; char s[99]; sprintf(s,"matrix_%02d.bin",c); FILE*h=fopen(s,"wb"); fwrite(n,4,1,h);
    for(long j=0;j<nn;j++){ fwrite(a+j*ld,8,nn,h); for(long i=0;i<nn;i++){double x=a[i+j*ld]; if(!isfinite(x))bad++; if(fabs(x)>mx)mx=fabs(x);} } fclose(h); }
  f(jz,ul,n,a,ia,ja,da,w,z,iz,jzz,dz,wk,lw,iw,liw,info,l1,l2);
  if(!q){ long nz=0; for(long j=0;j<nn;j++)for(long i=0;i<nn;i++) if(!isfinite(z[i+j*(long)dz[8]]))nz++;
    fprintf(stderr,"PDSYEVD call %d n %d lld %ld nb %d not finite in A %ld max|A| %.6e INFO %d not finite in Z %ld w1 %.6e wn %.6e align a %ld z %ld wk %ld\n",c,*n,ld,da[4],bad,mx,*info,nz,w[0],w[nn-1],(long)a%64,(long)z%64,(long)wk%64); fflush(stderr);} }

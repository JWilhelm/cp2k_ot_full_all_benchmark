/* spread.c: spread.x <in> <out> <k>: moves the k lowest (equal) eigenvalues L to L/2*(1+i/k), i=1..k, as the changed make_full_all does */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
void dsyevr_(char*,char*,char*,int*,double*,int*,double*,double*,int*,int*,double*,int*,double*,double*,int*,int*,double*,int*,int*,int*,int*,size_t,size_t,size_t);
void dgemm_(char*,char*,int*,int*,int*,double*,double*,int*,double*,int*,double*,double*,int*,size_t,size_t);
int main(int c,char**v){int n,k=atoi(v[3]),info,m,lw,liw,il=1;FILE*h=fopen(v[1],"rb");fread(&n,4,1,h);long N=n;double*a=malloc(8*N*N),*x=malloc(8*N*N),*z=malloc(8*N*k),*y=malloc(8*N*k),*w=malloc(8*N),o=0,one=1;fread(a,8,N*N,h);fclose(h);
 lw=40*n;liw=12*n;double*wk=malloc(8L*lw);int*iw=malloc(4L*liw),*is=malloc(8*N);memcpy(x,a,8*N*N);
 dsyevr_("V","I","U",&n,x,&n,&o,&o,&il,&k,&o,&m,w,z,&n,is,wk,&lw,iw,&liw,&info,1,1,1);printf("INFO %d w %.10f %.10f\n",info,w[0],w[k-1]);
 for(int i=0;i<k;i++)for(long j=0;j<N;j++)y[j+i*N]=z[j+i*N]*(w[0]/2*(1+(i+1.)/k)-w[0]);
 dgemm_("N","T",&n,&n,&k,&one,y,&n,z,&n,&one,a,&n,1,1);h=fopen(v[2],"wb");fwrite(&n,4,1,h);fwrite(a,8,N*N,h);fclose(h);return 0;}

/* serial.c: serial.x <matrix file>: DSYEVD, DSYEVR, DSYEV and the steps DSYTRD + DSTEDC / DSTEQR of LAPACK, with residual and orthogonality */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
void dsyevd_(char*,char*,int*,double*,int*,double*,double*,int*,int*,int*,int*,size_t,size_t);
void dsyev_(char*,char*,int*,double*,int*,double*,double*,int*,int*,size_t,size_t);
void dsyevr_(char*,char*,char*,int*,double*,int*,double*,double*,int*,int*,double*,int*,double*,double*,int*,int*,double*,int*,int*,int*,int*,size_t,size_t,size_t);
void dgemm_(char*,char*,int*,int*,int*,double*,double*,int*,double*,int*,double*,double*,int*,size_t,size_t);
char*openblas_get_config(void);
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static void check(const char*s,int n,double*a,double*z,double*w,int info,double t){
  long N=n,i,j,bad=0;double*b=malloc(8*N*N),*c=malloc(8*N*N),one=1,zero=0,r=0,o=0;
  for(i=0;i<N*N;i++)if(!isfinite(z[i]))bad++; for(i=0;i<n;i++)if(!isfinite(w[i]))bad++;
  dgemm_("N","N",&n,&n,&n,&one,a,&n,z,&n,&zero,b,&n,1,1); dgemm_("T","N",&n,&n,&n,&one,z,&n,z,&n,&zero,c,&n,1,1);
  for(j=0;j<N;j++)for(i=0;i<N;i++){double x=fabs(b[i+j*N]-w[j]*z[i+j*N]),y=fabs(c[i+j*N]-(i==j)); if(!(x<=r))r=x; if(!(y<=o))o=y;}
  printf("%-8s INFO %6d not finite %8ld residual %9.2e orthogonality %9.2e w1 %.8f wn %.8f %6.1f s\n",s,info,bad,r,o,w[0],w[n-1],t);fflush(stdout);free(b);free(c);}
int main(int c,char**v){int n,info,lw,liw,m;FILE*h=fopen(v[1],"rb");fread(&n,4,1,h);long N=n;double*a=malloc(8*N*N),*x=malloc(8*N*N),*z=malloc(8*N*N),*w=malloc(8*N);
  fread(a,8,N*N,h);fclose(h);printf("%s %s n %d\n",v[1],openblas_get_config(),n);
  lw=1+6*n+2*n*n;liw=3+5*n;double*k=malloc(8L*lw);int*ik=malloc(40L*n+99),*is=malloc(16L*n);double t;
  double asym=0;for(long j=0;j<N;j++)for(long i=0;i<j;i++){asym=fmax(asym,fabs(a[i+j*N]-a[j+i*N]));a[j+i*N]=a[i+j*N];} printf("largest asymmetry %.2e\n",asym);
  memcpy(x,a,8*N*N);t=now();dsyevd_("V","U",&n,x,&n,w,k,&lw,ik,&liw,&info,1,1);check("DSYEVD",n,a,x,w,info,now()-t);
  if(c>2)return 0;
  memcpy(x,a,8*N*N);double z0=0;int il=1,iu=n;liw=10*n;t=now();dsyevr_("V","A","U",&n,x,&n,&z0,&z0,&il,&iu,&z0,&m,w,z,&n,is,k,&lw,ik,&liw,&info,1,1,1);check("DSYEVR",n,a,z,w,info,now()-t);
  return 0;}

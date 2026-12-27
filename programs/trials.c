/* trials.c: trials.x <matrix file> <seed> <seconds>: DSYEVD for the matrix with random changes of its elements in the last digit, counts the failures;
   the tridiagonal matrix of every failure is written to fail_<library>_<seed>_<trial>.bin */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
void dsyevd_(char*,char*,int*,double*,int*,double*,double*,int*,int*,int*,int*,size_t,size_t);
void dsytrd_(char*,int*,double*,int*,double*,double*,double*,double*,int*,int*,size_t);
char*openblas_get_config(void);
int main(int c,char**v){int n,info,lw,liw;FILE*h=fopen(v[1],"rb");fread(&n,4,1,h);long N=n;double*a=malloc(8*N*N),*p=malloc(8*N*N),*x=malloc(8*N*N),*w=malloc(8*N);
  fread(a,8,N*N,h);fclose(h);int seed=atoi(v[2]);double sec=atof(v[3]);srand48(seed);lw=1+6*n+2*n*n;liw=3+5*n;double*k=malloc(8L*lw);int*ik=malloc(4L*liw);
  char lib[32];sscanf(openblas_get_config(),"%*s %31s",lib);int t=0,ni=0,nn=0;time_t t0=time(0);
  while(time(0)-t0<sec){ for(long j=0;j<N;j++)for(long i=0;i<=j;i++)p[i+j*N]=a[i+j*N]*(t||seed?1+4.4e-16*(drand48()-0.5):1);
    memcpy(x,p,8*N*N);dsyevd_("V","U",&n,x,&n,w,k,&lw,ik,&liw,&info,1,1);long bad=0;for(long i=0;i<N*N;i++)if(!isfinite(x[i]))bad++;for(int i=0;i<n;i++)if(!isfinite(w[i]))bad++;
    if(info||bad){ni+=info!=0;nn+=info==0;printf("  %s seed %d trial %d INFO %d not finite %ld\n",lib,seed,t,info,bad);
      double*d=malloc(8*N),*e=malloc(8*N),*tau=malloc(8*N);dsytrd_("U",&n,p,&n,d,e,tau,k,&lw,&info,1);char s[99];sprintf(s,"fail_%s_%d_%d.bin",lib,seed,t);h=fopen(s,"wb");fwrite(&n,4,1,h);fwrite(d,8,N,h);fwrite(e,8,N-1,h);fclose(h);}
    t++;}
  printf("%s seed %d trials %d INFO>0 %d NaN with INFO=0 %d\n",lib,seed,t,ni,nn);return 0;}

/* tri.c: tri.x <tridiagonal matrix> <number of trials>: DSTEDC for the stored tridiagonal matrix, trial 0 unchanged, then with changes in the last digit */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
void dstedc_(char*,int*,double*,double*,double*,int*,double*,int*,int*,int*,int*,size_t);
int main(int c,char**v){int n,info;FILE*h=fopen(v[1],"rb");fread(&n,4,1,h);long N=n;double*d=malloc(8*N),*e=malloc(8*N),*x=malloc(8*N),*y=malloc(8*N),*z=malloc(8*N*N);
 fread(d,8,N,h);fread(e,8,N-1,h);fclose(h);int lw=1+4*n+n*n+1000,liw=3+5*n,nt=atoi(v[2]),f=0;double*w=malloc(8L*lw);int*iw=malloc(4L*liw);
 for(int t=0;t<nt;t++){for(int i=0;i<n;i++){x[i]=d[i]*(1+(t?4.4e-16*(drand48()-.5):0));if(i<n-1)y[i]=e[i]*(1+(t?4.4e-16*(drand48()-.5):0));}
  dstedc_("I",&n,x,y,z,&n,w,&lw,iw,&liw,&info,1);long b=0;for(long i=0;i<N*N;i++)if(!isfinite(z[i]))b++; if(info||b)f++; if(!t)printf("%s unchanged: INFO %d not finite %ld ",v[1],info,b);}
 printf("| failed %d of %d\n",f,nt);return 0;}

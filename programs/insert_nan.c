/* insert_nan.c: LD_PRELOAD library, sets one element of the eigenvectors of PDSYEVD/PZHEEVD call number NAN_CALL to NaN on rank 0 (row 1, last column; one block of the matrix); INFO stays 0 */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
static int c=0;
static void put(double*z,int n,long i){const char*e=getenv("NAN_CALL"),*r=getenv("OMPI_COMM_WORLD_RANK");c++;if(e&&atoi(e)==c&&(!r||atoi(r)==0)){z[i]=NAN;fprintf(stderr,"NaN put into call %d, matrix size %d\n",c,n);}}
typedef void (*fd)(char*,char*,int*,double*,int*,int*,int*,double*,double*,int*,int*,int*,double*,int*,int*,int*,int*,size_t,size_t);
void pdsyevd_(char*a,char*b,int*n,double*A,int*i,int*j,int*d,double*w,double*z,int*k,int*l,int*m,double*wk,int*lw,int*iw,int*liw,int*info,size_t s,size_t t){
 ((fd)dlsym(RTLD_NEXT,"pdsyevd_"))(a,b,n,A,i,j,d,w,z,k,l,m,wk,lw,iw,liw,info,s,t);if(*lw!=-1&&*liw!=-1)put(z,*n,(*n-1L)*m[8]);}
typedef void (*fz)(char*,char*,int*,double*,int*,int*,int*,double*,double*,int*,int*,int*,double*,int*,double*,int*,int*,int*,int*,size_t,size_t);
void pzheevd_(char*a,char*b,int*n,double*A,int*i,int*j,int*d,double*w,double*z,int*k,int*l,int*m,double*wk,int*lw,double*rw,int*lrw,int*iw,int*liw,int*info,size_t s,size_t t){
 ((fz)dlsym(RTLD_NEXT,"pzheevd_"))(a,b,n,A,i,j,d,w,z,k,l,m,wk,lw,rw,lrw,iw,liw,info,s,t);if(*lw!=-1&&*lrw!=-1&&*liw!=-1)put(z,*n,(*n-1L)*m[8]*2);}

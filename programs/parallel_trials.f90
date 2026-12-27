! parallel.x <matrix file>: PDSYEVD and PDSYEVR of ScaLAPACK for the stored matrix, block size 64 (block size 32 as second argument)
program parallel
 use mpi
 implicit none
 integer::n,ctx,np,me,nr,nc,mr,mc,info,nb,lr,lcol,desc(9),lw,liw,m,nz,i,j,ig,jg,s
 integer,external::numroc
 double precision,allocatable::g(:,:),a(:,:),b(:,:),z(:,:),w(:),wk(:),r(:,:)
 integer,allocatable::iw(:),sd(:)
 integer::ntr,nbad
 double precision,allocatable::rnd(:,:)
 character(200)::f; character(8)::name; double precision::t,q1(1),res,ort; integer::iq(1)
 call blacs_pinfo(me,np); nr=int(sqrt(dble(np))); do while(mod(np,nr)/=0); nr=nr-1; end do; nc=np/nr
 call blacs_get(-1,0,ctx); call blacs_gridinit(ctx,'R',nr,nc); call blacs_gridinfo(ctx,nr,nc,mr,mc)
 call get_command_argument(1,f); nb=64
 open(9,file=trim(f),access='stream',form='unformatted',status='old'); read(9) n; allocate(g(n,n),w(n)); read(9) g; close(9)
 lr=max(1,numroc(n,nb,mr,0,nr)); lcol=max(1,numroc(n,nb,mc,0,nc)); call descinit(desc,n,n,nb,nb,0,0,ctx,lr,info)
 allocate(a(lr,lcol),b(lr,lcol),z(lr,lcol),r(lr,lcol))
 do j=1,lcol; jg=((j-1)/nb*nc+mc)*nb+mod(j-1,nb)+1; do i=1,lr; ig=((i-1)/nb*nr+mr)*nb+mod(i-1,nb)+1
   if(ig<=n.and.jg<=n) a(i,j)=g(min(ig,jg),max(ig,jg)); end do; end do

 ntr=0; nbad=0; call random_seed(size=j); allocate(sd(j)); call get_command_argument(2,name); read(name,*) sd(1); sd=sd(1); call random_seed(put=sd)
 allocate(rnd(lr,lcol)); deallocate(r); q1=0; call pdsyevd('V','U',n,b,1,1,desc,w,z,1,1,desc,q1,-1,iq,-1,info); lw=2*int(q1(1))+3*n+64*n; liw=2*iq(1); allocate(wk(lw),iw(liw))
 t=mpi_wtime()
 do
  call random_number(rnd); b=a*(1+4.4d-16*(rnd-0.5d0)); z=0
  call pdsyevd('V','U',n,b,1,1,desc,w,z,1,1,desc,wk,lw,iw,liw,info)
  i=count(.not.(abs(z)<=huge(1d0))); m=info
  call mpi_allreduce(mpi_in_place,i,1,mpi_integer,mpi_sum,mpi_comm_world,j); call mpi_allreduce(mpi_in_place,m,1,mpi_integer,mpi_max,mpi_comm_world,j)
  ntr=ntr+1; if(i>0.or.m/=0) then; nbad=nbad+1; if(me==0) write(*,'(a,i4,4(a,i8))') '  trial',ntr,' INFO rank 0',info,' largest INFO',m,' not finite in Z',i,' in w',count(.not.(abs(w)<=huge(1d0))); end if
  q1=mpi_wtime()-t; call mpi_bcast(q1,1,mpi_double_precision,0,mpi_comm_world,j); if(q1(1)>240) exit
 end do
 if(me==0) write(*,*) 'ranks',np,'failed',nbad,'of',ntr
 call mpi_finalize(info)
end program

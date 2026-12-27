! parallel.x <matrix file>: PDSYEVD and PDSYEVR of ScaLAPACK for the stored matrix, block size 64 (block size 32 as second argument)
program parallel
 use mpi
 implicit none
 integer::n,ctx,np,me,nr,nc,mr,mc,info,nb,lr,lcol,desc(9),lw,liw,m,nz,i,j,ig,jg,s
 integer,external::numroc
 double precision,allocatable::g(:,:),a(:,:),b(:,:),z(:,:),w(:),wk(:),r(:,:)
 integer,allocatable::iw(:)
 character(200)::f; character(8)::name; double precision::t,q1(1),res,ort; integer::iq(1)
 call blacs_pinfo(me,np); nr=int(sqrt(dble(np))); do while(mod(np,nr)/=0); nr=nr-1; end do; nc=np/nr
 call blacs_get(-1,0,ctx); call blacs_gridinit(ctx,'R',nr,nc); call blacs_gridinfo(ctx,nr,nc,mr,mc)
 call get_command_argument(1,f); nb=64; if(command_argument_count()>1) nb=32
 open(9,file=trim(f),access='stream',form='unformatted',status='old'); read(9) n; allocate(g(n,n),w(n)); read(9) g; close(9)
 lr=max(1,numroc(n,nb,mr,0,nr)); lcol=max(1,numroc(n,nb,mc,0,nc)); call descinit(desc,n,n,nb,nb,0,0,ctx,lr,info)
 allocate(a(lr,lcol),b(lr,lcol),z(lr,lcol),r(lr,lcol))
 do j=1,lcol; jg=((j-1)/nb*nc+mc)*nb+mod(j-1,nb)+1; do i=1,lr; ig=((i-1)/nb*nr+mr)*nb+mod(i-1,nb)+1
   if(ig<=n.and.jg<=n) a(i,j)=g(min(ig,jg),max(ig,jg)); end do; end do
 do s=1,2
  b=a; z=0; w=0; t=mpi_wtime()
  if(s==1) then; name='PDSYEVD'
   call pdsyevd('V','U',n,b,1,1,desc,w,z,1,1,desc,q1,-1,iq,-1,info); lw=2*int(q1(1))+3*n+64*n; liw=2*iq(1); allocate(wk(lw),iw(liw))
   call pdsyevd('V','U',n,b,1,1,desc,w,z,1,1,desc,wk,lw,iw,liw,info)
  else; name='PDSYEVR'
   call pdsyevr('V','A','U',n,b,1,1,desc,0d0,0d0,1,n,m,nz,w,z,1,1,desc,q1,-1,iq,-1,info); lw=int(q1(1))+3*n; liw=iq(1); allocate(wk(lw),iw(liw))
   call pdsyevr('V','A','U',n,b,1,1,desc,0d0,0d0,1,n,m,nz,w,z,1,1,desc,wk,lw,iw,liw,info)
  end if
  deallocate(wk,iw); t=mpi_wtime()-t
  call pdgemm('N','N',n,n,n,1d0,a,1,1,desc,z,1,1,desc,0d0,r,1,1,desc)
  do j=1,lcol; jg=((j-1)/nb*nc+mc)*nb+mod(j-1,nb)+1; if(jg<=n) r(:,j)=r(:,j)-w(jg)*z(:,j); end do
  res=maxval(abs(r)); i=count(.not.(abs(z)<=huge(1d0)))
  call mpi_allreduce(mpi_in_place,res,1,mpi_double_precision,mpi_max,mpi_comm_world,j); call mpi_allreduce(mpi_in_place,i,1,mpi_integer,mpi_sum,mpi_comm_world,j)
  if(me==0) write(*,'(a8,a,i3,a,i7,a,i9,a,es9.2,a,2f16.8,f8.1,a)') name,' ranks',np,' INFO',info,' not finite',i,' residual',res,' w',w(1),w(n),t,' s'
 end do
 call mpi_finalize(info)
end program

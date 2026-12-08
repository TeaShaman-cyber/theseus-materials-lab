! Within one atom, Q is the same across modes/spins; phase is outside
! the projector sum. B is independent of mode. No persistent cache.
subroutine factored()
integer :: na,nt,mu,ig,ipert,is,mode,j,first,last,np,lane,nlane,ncol
complex(dp) :: fact,zsum,u1,u2,u3
complex(dp),allocatable :: coeff(:,:),result(:,:),phase(:),alpha(:,:)
logical,allocatable :: active(:)
fact=cmplx(0._dp,-tpiba,dp)
aux=(0._dp,0._dp)
nlane=npe*nspin_mag
allocate(coeff(n_entries,nlane+nspin_mag),result(ngm,nlane+nspin_mag))
allocate(phase(ngm),alpha(ngm,npe),active(npe))
do na=1,nat
  nt=ityp(na);mu=3*(na-1)
  first=0;last=0
  do j=1,n_entries
    if(ijh_map(1,j)/=nt) cycle
    if(first==0) first=j
    last=j
  enddo
  if(first==0) cycle
  np=last-first+1
  if(any(ijh_map(1,first:last)/=nt)) stop 8
  do ig=1,ngm
    phase(ig)=eigts1(mill(1,ig),na)*eigts2(mill(2,ig),na)*eigts3(mill(3,ig),na)*eigqts(na)
  enddo
  do ipert=1,npe
    mode=mode0+ipert
    u1=u(mu+1,mode);u2=u(mu+2,mode);u3=u(mu+3,mode)
    active(ipert)=abs(u1)+abs(u2)+abs(u3)>=1.e-12_dp
    if(active(ipert)) alpha(:,ipert)=qpg(1,:)*u1+qpg(2,:)*u2+qpg(3,:)*u3
    do is=1,nspin_mag
      lane=(ipert-1)*nspin_mag+is
      do j=1,np
        ig=ijh_map(2,first+j-1)
        zsum=dbecsum(ig,na,is,ipert)
        if(active(ipert)) zsum=zsum+(alphasum(ig,1,na,is)*u1+alphasum(ig,2,na,is)*u2+alphasum(ig,3,na,is)*u3)
        coeff(j,lane)=zsum
        if(okpaw) becsumort(ig,na,is,mode)=zsum
      enddo
    enddo
  enddo
  ncol=nlane
  if(any(active)) then
    ncol=nlane+nspin_mag
    do is=1,nspin_mag
      do j=1,np
        coeff(j,nlane+is)=fact*becsum(ijh_map(2,first+j-1),na,is)
      enddo
    enddo
  endif
  call zgemm('N','N',ngm,ncol,np,(1._dp,0._dp),qgm_all(1,first),ngm,coeff,n_entries,(0._dp,0._dp),result,ngm)
  do ipert=1,npe
    do is=1,nspin_mag
      lane=(ipert-1)*nspin_mag+is
      if(active(ipert)) then
        aux(:,is,ipert)=aux(:,is,ipert)+phase*(result(:,lane)+alpha(:,ipert)*result(:,nlane+is))
      else
        aux(:,is,ipert)=aux(:,is,ipert)+phase*result(:,lane)
      endif
    enddo
  enddo
enddo
end subroutine

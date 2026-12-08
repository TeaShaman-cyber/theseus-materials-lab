subroutine fused()
integer::ientry,nt,ijh,na,mu,ig,ipert,is,mode
complex(dp)::fact,zsum,bb,u1,u2,u3,fact_alpha_bb
complex(dp),allocatable::sk(:),phase(:),acache(:,:)
logical,allocatable::active(:)
fact=cmplx(0._dp,-tpiba,dp)
aux=(0._dp,0._dp)
allocate(sk(ngm),phase(ngm),acache(ngm,npe),active(npe))
do na=1,nat
  nt=ityp(na);mu=3*(na-1)
  do ig=1,ngm
    phase(ig)=eigts1(mill(1,ig),na)*eigts2(mill(2,ig),na)*eigts3(mill(3,ig),na)*eigqts(na)
  enddo
  do ipert=1,npe
    mode=mode0+ipert
    u1=u(mu+1,mode);u2=u(mu+2,mode);u3=u(mu+3,mode)
    active(ipert)=abs(u1)+abs(u2)+abs(u3)>=1.e-12_dp
    if(active(ipert)) acache(:,ipert)=qpg(1,:)*u1+qpg(2,:)*u2+qpg(3,:)*u3
  enddo
  do ientry=1,n_entries
    if(ijh_map(1,ientry)/=nt) cycle
    ijh=ijh_map(2,ientry)
    sk=phase*qgm_all(:,ientry)
    do ipert=1,npe
      mode=mode0+ipert
      u1=u(mu+1,mode);u2=u(mu+2,mode);u3=u(mu+3,mode)
      do is=1,nspin_mag
        zsum=dbecsum(ijh,na,is,ipert)
        if(active(ipert)) then
          zsum=zsum+(alphasum(ijh,1,na,is)*u1+alphasum(ijh,2,na,is)*u2+alphasum(ijh,3,na,is)*u3)
          fact_alpha_bb=fact*becsum(ijh,na,is)
          do ig=1,ngm
            aux(ig,is,ipert)=aux(ig,is,ipert)+(zsum+fact_alpha_bb*acache(ig,ipert))*sk(ig)
          enddo
        else
          call zaxpy(ngm,zsum,sk,1,aux(1,is,ipert),1)
        endif
        if(okpaw) becsumort(ijh,na,is,mode)=zsum
      enddo
    enddo
  enddo
enddo
end subroutine

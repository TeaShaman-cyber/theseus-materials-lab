! Independent sampled reference: evaluate the un-factored expression in
! binary128 from the same binary64 inputs. Scale by sum of absolute
! un-cancelled contributions, not by a possibly near-zero final result.
subroutine certify(c,which)
integer,intent(in)::c,which
integer,parameter::qp=selected_real_kind(33)
integer::sample,ig,na,ientry,ijh,nt,ipert,is,mu,mode,k
complex(qp)::total,phase,sk,z,alpha,term,disp(3),f,b
real(qp)::scale,zscale,ascale,e,worst
logical::active
worst=0
f=cmplx(0._qp,-real(tpiba,qp),qp)
do sample=1,3
  ig=1+(ngm-1)*(sample-1)/2
  do ipert=1,npe
    mode=mode0+ipert
    do is=1,nspin_mag
      total=0;scale=0
      do na=1,nat
        nt=ityp(na);mu=3*(na-1)
        disp=cmplx(u(mu+1:mu+3,mode),kind=qp)
        active=abs(u(mu+1,mode))+abs(u(mu+2,mode))+abs(u(mu+3,mode))>=1.e-12_dp
        phase=cmplx(eigts1(mill(1,ig),na),kind=qp)*cmplx(eigts2(mill(2,ig),na),kind=qp)* &
              cmplx(eigts3(mill(3,ig),na),kind=qp)*cmplx(eigqts(na),kind=qp)
        alpha=0;ascale=0
        if(active) then
          do k=1,3
            alpha=alpha+real(qpg(k,ig),qp)*disp(k)
            ascale=ascale+abs(real(qpg(k,ig),qp)*disp(k))
          enddo
        endif
        do ientry=1,n_entries
          if(ijh_map(1,ientry)/=nt) cycle
          ijh=ijh_map(2,ientry)
          sk=phase*cmplx(qgm_all(ig,ientry),kind=qp)
          z=cmplx(dbecsum(ijh,na,is,ipert),kind=qp);zscale=abs(z)
          b=0
          if(active) then
            do k=1,3
              term=cmplx(alphasum(ijh,k,na,is),kind=qp)*disp(k)
              z=z+term;zscale=zscale+abs(term)
            enddo
            b=f*cmplx(becsum(ijh,na,is),kind=qp)
          endif
          total=total+z*sk+b*alpha*sk
          scale=scale+abs(sk)*(zscale+abs(b)*ascale)
        enddo
      enddo
      e=abs(cmplx(aux(ig,is,ipert),kind=qp)-total)
      if(scale>0) then
        worst=max(worst,e/scale)
      else if(e/=0) then
        stop 6
      endif
    enddo
  enddo
enddo
print '(A,I0,A,I0,A,ES13.5)', 'FP128 case=',c,' variant=',which,' scaled_error=',worst
! Empirical acceptance threshold, not a proved BLAS error bound.
if(.not.(worst<=1.e-12_qp)) stop 6
end subroutine

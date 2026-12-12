      do k=kstart,klast,lstep
        do i=istart,ilast,lstep
         do j=2,jmax-1
          qem=(qp(i+1,j,k)-qp(i-1,j,k))*0.5d0
          qsm=(qp(i,j,k+1)-qp(i,j,k-1))*0.5d0
          qep=(qp(i+1,j,k)+qp(i-1,j,k))*0.5d0
          qsp=(qp(i,j,k+1)+qp(i,j,k-1))*0.5d0
          qeh=(qp(i+1,j+1,k)-qp(i+1,j-1,k)
      1         -qp(i-1,j+1,k)+qp(i-1,j-1,k))*0.25d0
          qhs=(qp(i,j+1,k+1)-qp(i,j+1,k-1)
      1         -qp(i,j-1,k+1)+qp(i,j-1,k-1))*0.25d0
          qse=(qp(i+1,j,k+1)-qp(i+1,j,k-1)
      1         -qp(i-1,j,k+1)+qp(i-1,j,k-1))*0.25d0
          g2=gam2(i,j,k)
           aa(j)=alp2(i,j,k)-0.5d0*g2
           cc(j)=alp2(i,j,k)+0.5d0*g2
           bb(j)=-2.0d0*(alp1(i,j,k)+alp2(i,j,k)+alp3(i,j,k))
           rest=2.0d0*(alp1(i,j,k)*qep+alp3(i,j,k)*qsp
       1          +bet1(i,j,k)*qeh+bet2(i,j,k)*qhs+bet3(i,j,k)*qse)
       2          +(gam1(i,j,k))*qem
       3          +(gam3(i,j,k))*qsm
           rr(j)=dp(i,j,k)-rest
c residual with the current values
           res=aa(j)*qp(i,j-1,k)+bb(j)*qp(i,j,k)+cc(j)*qp(i,j+1,k)-rr(j)
           resp=resp+res**2
          enddo
c boundary j=1
          if (inref(i,1,k)) then
           aa(2)=0.0d0
          else
           bb(2)=bb(2)+aa(2)
           aa(2)=0.0d0
          endif
c boundary j=jmax
          jm=jmax-1
          if (inref(i,jmax,k)) then
           cc(jm)=0.0d0
          else
           bb(jm)=bb(jm)+cc(jm)
           cc(jm)=0.0d0
          endif
c TDMA (Thomas)
          do j=3,jm
           f=aa(j)/bb(j-1)
           bb(j)=bb(j)-f*cc(j-1)
           rr(j)=rr(j)-f*rr(j-1)
          enddo
          qn(jm)=rr(jm)/bb(jm)
          do j=jm-1,2,-1
           qn(j)=(rr(j)-cc(j)*qn(j+1))/bb(j)
          enddo
          do j=2,jm
           qp(i,j,k)=qp(i,j,k)+acp*(qn(j)-qp(i,j,k))
          enddo
         enddo
       enddo

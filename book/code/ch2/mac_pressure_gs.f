      do m=1,mmax2
       do l=1,2
        if (l.eq.1) then
         jstart=2
         jlast=jmax-1
         istart=2
         ilast=imax-1
         lstep=1
        endif
        if (l.eq.2) then
         jstart=jmax-1
         jlast=2
         istart=imax-1
         ilast=2
         lstep=-1
        endif
c
c top&bottom
        do i=1,imax
         p(i,1)=p(i,2)
         p(i,jmax  )=p(i,jmax-1)
        enddo
c right&left
        do j=1,jmax
         p(1,j)=p(2,j)
         p(imax,j)=0.0d0
        enddo
c
c Gauss-Seidel method
c
        do j=jstart,jlast
         do i=istart,ilast
          pe=(p(i+1,j)-p(i-1,j))*0.5
          pn=(p(i,j+1)-p(i,j-1))*0.5
          pep=(p(i+1,j)+p(i-1,j))*0.5
          pnp=(p(i,j+1)+p(i,j-1))*0.5
          pen=(p(i+1,j+1)-p(i+1,j-1)-p(i-1,j+1)+p(i-1,j-1))*0.25
c
c parfect cof
          co1=(alpha(i,j)*xee(i,j)-2.0d0*beta(i,j)*xen(i,j)+ganma(i,j)*xnn(i,j))
          co2=(alpha(i,j)*xee(i,j)-2.0d0*beta(i,j)*xen(i,j)+ganma(i,j)*xnn(i,j))
          co3=(alpha(i,j)*yee(i,j)-2.0d0*beta(i,j)*yen(i,j)+ganma(i,j)*ynn(i,j))
          co4=(alpha(i,j)*yee(i,j)-2.0d0*beta(i,j)*yen(i,j)+ganma(i,j)*ynn(i,j))
c
          c2=-2.0d0*ya(i,j)**2*(alpha(i,j)+ganma(i,j))
          s2=(2.0d0*alpha(i,j)*pep-2.0d0*beta(i,j)*pen+2.0d0*ganma(i,j)*pnp)*ya(i,j)**2
     .      +1.0d0*(co1*ye(i,j)*pn-co2*yn(i,j)*pe+co3*xn(i,j)*pe-co4*xe(i,j)*pn)*ya(i,j)**3
          sp=(dp(i,j)-s2)/c2-p(i,j)
          p(i,j)=p(i,j)+acp*sp
         enddo
        enddo
c
       enddo
      enddo

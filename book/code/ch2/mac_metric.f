      do j=2,jmax-1
       do i=2,imax-1
        xe(i,j)=(x(i+1,j)-x(i-1,j))*0.5d0
        ye(i,j)=(y(i+1,j)-y(i-1,j))*0.5d0
        xn(i,j)=(x(i,j+1)-x(i,j-1))*0.5d0
        yn(i,j)=(y(i,j+1)-y(i,j-1))*0.5d0
        xee(i,j)=(x(i+1,j)-2.*x(i,j)+x(i-1,j))
        xen(i,j)=(x(i+1,j+1)-x(i+1,j-1)-x(i-1,j+1)+x(i-1,j-1))*0.25d0
        xnn(i,j)=(x(i,j+1)-2.*x(i,j)+x(i,j-1))
        yee(i,j)=(y(i+1,j)-2.*y(i,j)+y(i-1,j))
        yen(i,j)=(y(i+1,j+1)-y(i+1,j-1)-y(i-1,j+1)+y(i-1,j-1))*0.25d0
        ynn(i,j)=(y(i,j+1)-2.*y(i,j)+y(i,j-1))
        ya(i,j)=1./(xe(i,j)*yn(i,j)-ye(i,j)*xn(i,j))
       enddo
      enddo
c
      do j=2,jmax-1
       do i=2,imax-1
        alpha(i,j)=xn(i,j)**2+yn(i,j)**2
        beta(i,j)=xe(i,j)*xn(i,j)+ye(i,j)*yn(i,j)
        ganma(i,j)=xe(i,j)**2+ye(i,j)**2
        cof1(i,j)=(alpha(i,j)*xee(i,j)-2.0d0*beta(i,j)*xen(i,j)+ganma(i,j)*xnn(i,j))
        cof2(i,j)=(alpha(i,j)*yee(i,j)-2.0d0*beta(i,j)*yen(i,j)+ganma(i,j)*ynn(i,j))
       enddo
      enddo

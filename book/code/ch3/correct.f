        do k=1,kmax
         do j=1,jmax
          do i=1,imax
           pinc(i,j,k)=qp(i,j,k)-p(i,j,k)
          enddo
         enddo
        enddo
       do k=kstart,klast,lstep
        do j=jstart,jlast,lstep
         do i=istart,ilast,lstep
           pincex=ex(i,j,k)*(pinc(i+1,j,k)-pinc(i-1,j,k))*0.5d0
           pinchx=hx(i,j,k)*(pinc(i,j+1,k)-pinc(i,j-1,k))*0.5d0
           pincsx=sx(i,j,k)*(pinc(i,j,k+1)-pinc(i,j,k-1))*0.5d0
           pincey=ey(i,j,k)*(pinc(i+1,j,k)-pinc(i-1,j,k))*0.5d0
           pinchy=hy(i,j,k)*(pinc(i,j+1,k)-pinc(i,j-1,k))*0.5d0
           pincsy=sy(i,j,k)*(pinc(i,j,k+1)-pinc(i,j,k-1))*0.5d0
           pincez=ez(i,j,k)*(pinc(i+1,j,k)-pinc(i-1,j,k))*0.5d0
           pinchz=hz(i,j,k)*(pinc(i,j+1,k)-pinc(i,j-1,k))*0.5d0
           pincsz=sz(i,j,k)*(pinc(i,j,k+1)-pinc(i,j,k-1))*0.5d0
           pincx=pincex+pinchx+pincsx
           pincy=pincey+pinchy+pincsy
           pincz=pincez+pinchz+pincsz
           u(i,j,k)=u(i,j,k)-pincx*dt
           v(i,j,k)=v(i,j,k)-pincy*dt
           w(i,j,k)=w(i,j,k)-pincz*dt
         enddo
        enddo
       enddo

c+++++++++++++++++++++++
c Pressure update
c+++++++++++++++++++++++
        do k=1,kmax
         do j=1,jmax
          do i=1,imax
           if (i.gt.1.and.i.lt.imax.and.j.gt.1.and.j.lt.jmax.and.
      1         k.gt.1.and.k.lt.kmax) p(i,j,k)=qp(i,j,k)
          enddo
         enddo
        enddo

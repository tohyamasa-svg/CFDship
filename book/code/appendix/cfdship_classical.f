c=======================================================================
c  CFDShip CLASSICAL
c    Steady viscous flow around a ship hull with a free surface.
c    - incompressible Navier-Stokes equations on a boundary-fitted
c      single-block grid (finite differences, collocated variables)
c    - fractional step method (incremental pressure correction,
c      Rhie-Chow type coupling), line SOR for the pressure equation
c    - advection: 1st-order upwind + MUSCL-TVD (van Leer) correction
c    - turbulence: Baldwin-Lomax model
c    - free surface: height function h, kinematic condition,
c      dynamic condition p = h/Fn**2, moving grid
c
c  Nondimensional with the hull length L, the speed U and the density.
c  Coordinates: x downstream, y to starboard/port (half domain),
c  z downward; h is the wave height (upward).
c
c  Files read : cfdship_input.dat, cfdship_gridin.xyz,
c               cfdship_restart.dat (restart), cfdship_transom.txt and
c               cfdship_lid.txt (both optional)
c  Files written : cfdship_output.tec, cfdship_restart.dat,
c               cfdship_surface.tec, cfdship_wave_profile.tec,
c               cfdship_report.txt, cfdship_hist.dat
c=======================================================================
      program main
      include 'cfdship.inc'
c
      call input
      call grids
c
      open(21,file='cfdship_hist.dat',status='unknown')
      write(21,'(a)') '# n  time  res_mom(rms du/dt)  res_mom_max'//
     1 '  res_poisson  div_rms  Cf  Cp  Ct  hmax  hmin'
c
      do n=1,nmax
       nn=1
       if (nmax >= 1000) nn=nmax/1000
       if (mod(n,nn).eq.0) call resistance
       call nsv
       if (num_fs.eq.1) call fsc
       if (nmovg.ge.1) then
        call movegrid
        call metric
       endif
       call pressure
       if (mod(n,10).eq.0.and.num_turb.eq.1) call bl
       if (mod(n,ndiag).eq.0) then
        call divcheck
        hmx=-1.0d30
        hmn= 1.0d30
        do j=1,jmax
         do i=1,imax
          hmx=max(hmx,h(i,j,1))
          hmn=min(hmn,h(i,j,1))
         enddo
        enddo
        write(21,'(i7,f9.3,9es13.4)') n,n*dt,resmom,resmax,respois,
     1        divrms,cf,cp,cf+cp,hmx,hmn
        call flush(21)
        if (resmom.ne.resmom) then
         print *,'NaN detected. stop at n=',n
         exit
        endif
       endif
      enddo
      close(21)
c
      call output
      stop
      end
c
c=======================================================================
c  input : parameters, boundary boxes, transom and lid files
c=======================================================================
      subroutine input
      include 'cfdship.inc'
c
      pi=4.0d0*datan(1.0d0)
      crc=0.02d0
      nramp=1000
c
      open(5,file='cfdship_input.dat',status='old')
      read(5,*) numrst
      read(5,*) nmax
      read(5,*) re
      vis=1./re
      read(5,*) fdn
      fdnsi=1./(fdn**2)
      read(5,*) dt
      ddt=1./dt
      read(5,*) act
      read(5,*) mmax_v
      read(5,*) mmax_p
      read(5,*) mmax_c
      read(5,*) acu
      read(5,*) acp
      read(5,*) ndum
      read(5,*) num_turb
      read(5,*) num_intg
      read(5,*) num_fs
      read(5,*) ihmin,ihmax,jhmin,jhmax,khmin,khmax
      read(5,*) mmaxf
      read(5,*) acf
      read(5,*) imin_p,imax_p,jmin_p,jmax_p,kmin_p,kmax_p
      read(5,*) lmax
      read(5,*) nup1d
      do l=1,lmax
       read(5,*) (numbd(l,m),m=1,7)
      enddo
c     optional lines: history interval, damping beach, Rhie-Chow coef.
      ndiag=10
      cdamp=0.0d0
      ndamp=0
      ndampi=0
      read(5,*,end=900,err=900) ndiag
      read(5,*,end=900,err=900) ndum
      read(5,*,end=900,err=900) cdamp,ndamp
      read(5,*,end=900,err=900) ndampi
      do l=1,5
       read(5,*,end=900,err=900) ndum
      enddo
      read(5,*,end=900,err=900) crc
 900  continue
      close(5)
      if (ndamp.lt.0) ndamp=0
      if (ndampi.lt.0) ndampi=0
      if (ndiag.lt.1) ndiag=10
c
c     transom stern (1): moving grid on the fore part only
      ntr=0
      open(17,file='cfdship_transom.txt',status='old',err=905)
      read(17,*,end=904,err=904) ntr
 904  close(17)
 905  continue
      nmovg=7
      if (ntr.eq.1) nmovg=10
      if (num_fs.ne.1) nmovg=0
c
c     lid: number of nodes, then i j hlid (height of the hull above the
c     rest water line over the free-surface node)
      nlid=0
      cplid=0.0d0
      do j=1,jn
       do i=1,in
        klid(i,j)=0
        hlid(i,j)=0.0d0
       enddo
      enddo
      open(17,file='cfdship_lid.txt',status='old',err=915)
      read(17,*,end=914,err=914) nl
      do l=1,nl
       read(17,*,end=914,err=914) i,j,hl
       if (i.ge.1.and.i.le.in.and.j.ge.1.and.j.le.jn) then
        klid(i,j)=1
        hlid(i,j)=hl
        nlid=nlid+1
       endif
      enddo
 914  close(17)
 915  continue
      if (num_fs.ne.1) nlid=0
c
      print *,'CFDShip CLASSICAL'
      print *,' Rn=',re,' Fn=',fdn,' dt=',dt,' steps=',nmax
      print *,' free surface=',num_fs,' moving grid=',nmovg,
     1        ' lid nodes=',nlid
c
      do k=1,kmax
       do j=1,jmax
        do i=1,imax
         u(i,j,k)= 0.0d0
         v(i,j,k)= 0.0d0
         w(i,j,k)= 0.0d0
         p(i,j,k)= 0.0d0
         ut(i,j,k)=0.0d0
         h(i,j,k)= 0.0d0
         qp(i,j,k)= 0.0d0
        enddo
       enddo
      enddo
      return
      end
c
c=======================================================================
c  grids : grid file, restart file, rest grid and metrics
c=======================================================================
      subroutine grids
      include 'cfdship.inc'
c
      open(5,file='cfdship_gridin.xyz',status='old')
      read(5,*) izone,imax,jmax,kmax
      read(5,2004) (((x(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      read(5,2004) (((y(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      read(5,2004) (((z(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
 2004 format(6e16.8)
      close(5)
      if (numrst.eq.1) then
       open(5,file='cfdship_restart.dat',status='old')
       read(5,*) izone,imax,jmax,kmax
       read(5,2004) (((x(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
       read(5,2004) (((y(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
       read(5,2004) (((z(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
       read(5,2004) (((u(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
       read(5,2004) (((v(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
       read(5,2004) (((w(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
       read(5,2004) (((p(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
       read(5,2004) (((h(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
       read(5,2004) (((qp(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
       close(5)
      endif
      call restgrid
      call metric
      return
      end
c
c=======================================================================
c  metric : metrics of the curvilinear grid (2nd-order differences,
c           one-sided on the boundaries)
c=======================================================================
      subroutine metric
      include 'cfdship.inc'
c
c     interior points
      do k=2,kmax-1
       do j=2,jmax-1
        do i=2,imax-1
         xe=(x(i+1,j,k)-x(i-1,j,k))*0.5d0
         ye=(y(i+1,j,k)-y(i-1,j,k))*0.5d0
         ze=(z(i+1,j,k)-z(i-1,j,k))*0.5d0
         xh=(x(i,j+1,k)-x(i,j-1,k))*0.5d0
         yh=(y(i,j+1,k)-y(i,j-1,k))*0.5d0
         zh=(z(i,j+1,k)-z(i,j-1,k))*0.5d0
         xs=(x(i,j,k+1)-x(i,j,k-1))*0.5d0
         ys=(y(i,j,k+1)-y(i,j,k-1))*0.5d0
         zs=(z(i,j,k+1)-z(i,j,k-1))*0.5d0
         call metset(i,j,k,xe,ye,ze,xh,yh,zh,xs,ys,zs)
        enddo
       enddo
      enddo
c     faces i = 1 and i = imax
      do k=2,kmax-1
       do j=2,jmax-1
        xe=(-3.*x(1,j,k)+4.*x(2,j,k)-x(3,j,k))*0.5d0
        ye=(-3.*y(1,j,k)+4.*y(2,j,k)-y(3,j,k))*0.5d0
        ze=(-3.*z(1,j,k)+4.*z(2,j,k)-z(3,j,k))*0.5d0
        xh=(x(1,j+1,k)-x(1,j-1,k))*0.5d0
        yh=(y(1,j+1,k)-y(1,j-1,k))*0.5d0
        zh=(z(1,j+1,k)-z(1,j-1,k))*0.5d0
        xs=(x(1,j,k+1)-x(1,j,k-1))*0.5d0
        ys=(y(1,j,k+1)-y(1,j,k-1))*0.5d0
        zs=(z(1,j,k+1)-z(1,j,k-1))*0.5d0
        call metset(1,j,k,xe,ye,ze,xh,yh,zh,xs,ys,zs)
        xe=(x(imax-2,j,k)-4.*x(imax-1,j,k)+3.*x(imax,j,k))*0.5d0
        ye=(y(imax-2,j,k)-4.*y(imax-1,j,k)+3.*y(imax,j,k))*0.5d0
        ze=(z(imax-2,j,k)-4.*z(imax-1,j,k)+3.*z(imax,j,k))*0.5d0
        xh=(x(imax,j+1,k)-x(imax,j-1,k))*0.5d0
        yh=(y(imax,j+1,k)-y(imax,j-1,k))*0.5d0
        zh=(z(imax,j+1,k)-z(imax,j-1,k))*0.5d0
        xs=(x(imax,j,k+1)-x(imax,j,k-1))*0.5d0
        ys=(y(imax,j,k+1)-y(imax,j,k-1))*0.5d0
        zs=(z(imax,j,k+1)-z(imax,j,k-1))*0.5d0
        call metset(imax,j,k,xe,ye,ze,xh,yh,zh,xs,ys,zs)
       enddo
      enddo
c     faces j = 1 and j = jmax
      do k=2,kmax-1
       do i=2,imax-1
        xe=(x(i+1,1,k)-x(i-1,1,k))*0.5d0
        ye=(y(i+1,1,k)-y(i-1,1,k))*0.5d0
        ze=(z(i+1,1,k)-z(i-1,1,k))*0.5d0
        xh=(-3.*x(i,1,k)+4.*x(i,2,k)-x(i,3,k))*0.5d0
        yh=(-3.*y(i,1,k)+4.*y(i,2,k)-y(i,3,k))*0.5d0
        zh=(-3.*z(i,1,k)+4.*z(i,2,k)-z(i,3,k))*0.5d0
        xs=(x(i,1,k+1)-x(i,1,k-1))*0.5d0
        ys=(y(i,1,k+1)-y(i,1,k-1))*0.5d0
        zs=(z(i,1,k+1)-z(i,1,k-1))*0.5d0
        call metset(i,1,k,xe,ye,ze,xh,yh,zh,xs,ys,zs)
        xe=(x(i+1,jmax,k)-x(i-1,jmax,k))*0.5d0
        ye=(y(i+1,jmax,k)-y(i-1,jmax,k))*0.5d0
        ze=(z(i+1,jmax,k)-z(i-1,jmax,k))*0.5d0
        xh=(x(i,jmax-2,k)-4.*x(i,jmax-1,k)+3.*x(i,jmax,k))*0.5d0
        yh=(y(i,jmax-2,k)-4.*y(i,jmax-1,k)+3.*y(i,jmax,k))*0.5d0
        zh=(z(i,jmax-2,k)-4.*z(i,jmax-1,k)+3.*z(i,jmax,k))*0.5d0
        xs=(x(i,jmax,k+1)-x(i,jmax,k-1))*0.5d0
        ys=(y(i,jmax,k+1)-y(i,jmax,k-1))*0.5d0
        zs=(z(i,jmax,k+1)-z(i,jmax,k-1))*0.5d0
        call metset(i,jmax,k,xe,ye,ze,xh,yh,zh,xs,ys,zs)
       enddo
      enddo
c     faces k = 1 and k = kmax
      do j=2,jmax-1
       do i=2,imax-1
        xe=(x(i+1,j,1)-x(i-1,j,1))*0.5d0
        ye=(y(i+1,j,1)-y(i-1,j,1))*0.5d0
        ze=(z(i+1,j,1)-z(i-1,j,1))*0.5d0
        xh=(x(i,j+1,1)-x(i,j-1,1))*0.5d0
        yh=(y(i,j+1,1)-y(i,j-1,1))*0.5d0
        zh=(z(i,j+1,1)-z(i,j-1,1))*0.5d0
        xs=(-3.*x(i,j,1)+4.*x(i,j,2)-x(i,j,3))*0.5d0
        ys=(-3.*y(i,j,1)+4.*y(i,j,2)-y(i,j,3))*0.5d0
        zs=(-3.*z(i,j,1)+4.*z(i,j,2)-z(i,j,3))*0.5d0
        call metset(i,j,1,xe,ye,ze,xh,yh,zh,xs,ys,zs)
        xe=(x(i+1,j,kmax)-x(i-1,j,kmax))*0.5d0
        ye=(y(i+1,j,kmax)-y(i-1,j,kmax))*0.5d0
        ze=(z(i+1,j,kmax)-z(i-1,j,kmax))*0.5d0
        xh=(x(i,j+1,kmax)-x(i,j-1,kmax))*0.5d0
        yh=(y(i,j+1,kmax)-y(i,j-1,kmax))*0.5d0
        zh=(z(i,j+1,kmax)-z(i,j-1,kmax))*0.5d0
        xs=(x(i,j,kmax-2)-4.*x(i,j,kmax-1)+3.*x(i,j,kmax))*0.5d0
        ys=(y(i,j,kmax-2)-4.*y(i,j,kmax-1)+3.*y(i,j,kmax))*0.5d0
        zs=(z(i,j,kmax-2)-4.*z(i,j,kmax-1)+3.*z(i,j,kmax))*0.5d0
        call metset(i,j,kmax,xe,ye,ze,xh,yh,zh,xs,ys,zs)
       enddo
      enddo
c     coefficients of the advection and viscous terms
      do k=2,kmax-1
       do j=2,jmax-1
        do i=2,imax-1
         alp1(i,j,k)=ex(i,j,k)**2+ey(i,j,k)**2+ez(i,j,k)**2
         alp2(i,j,k)=hx(i,j,k)**2+hy(i,j,k)**2+hz(i,j,k)**2
         alp3(i,j,k)=sx(i,j,k)**2+sy(i,j,k)**2+sz(i,j,k)**2
         bet1(i,j,k)=
     1     (ex(i,j,k)*hx(i,j,k)+ey(i,j,k)*hy(i,j,k)+ez(i,j,k)*hz(i,j,k))
         bet2(i,j,k)=
     1     (hx(i,j,k)*sx(i,j,k)+hy(i,j,k)*sy(i,j,k)+hz(i,j,k)*sz(i,j,k))
         bet3(i,j,k)=
     1     (sx(i,j,k)*ex(i,j,k)+sy(i,j,k)*ey(i,j,k)+sz(i,j,k)*ez(i,j,k))
         exe=(ex(i+1,j,k)-ex(i-1,j,k))*0.5d0
         hxe=(hx(i+1,j,k)-hx(i-1,j,k))*0.5d0
         sxe=(sx(i+1,j,k)-sx(i-1,j,k))*0.5d0
         eye=(ey(i+1,j,k)-ey(i-1,j,k))*0.5d0
         hye=(hy(i+1,j,k)-hy(i-1,j,k))*0.5d0
         sye=(sy(i+1,j,k)-sy(i-1,j,k))*0.5d0
         eze=(ez(i+1,j,k)-ez(i-1,j,k))*0.5d0
         hze=(hz(i+1,j,k)-hz(i-1,j,k))*0.5d0
         sze=(sz(i+1,j,k)-sz(i-1,j,k))*0.5d0
         exh=(ex(i,j+1,k)-ex(i,j-1,k))*0.5d0
         hxh=(hx(i,j+1,k)-hx(i,j-1,k))*0.5d0
         sxh=(sx(i,j+1,k)-sx(i,j-1,k))*0.5d0
         eyh=(ey(i,j+1,k)-ey(i,j-1,k))*0.5d0
         hyh=(hy(i,j+1,k)-hy(i,j-1,k))*0.5d0
         syh=(sy(i,j+1,k)-sy(i,j-1,k))*0.5d0
         ezh=(ez(i,j+1,k)-ez(i,j-1,k))*0.5d0
         hzh=(hz(i,j+1,k)-hz(i,j-1,k))*0.5d0
         szh=(sz(i,j+1,k)-sz(i,j-1,k))*0.5d0
         exs=(ex(i,j,k+1)-ex(i,j,k-1))*0.5d0
         hxs=(hx(i,j,k+1)-hx(i,j,k-1))*0.5d0
         sxs=(sx(i,j,k+1)-sx(i,j,k-1))*0.5d0
         eys=(ey(i,j,k+1)-ey(i,j,k-1))*0.5d0
         hys=(hy(i,j,k+1)-hy(i,j,k-1))*0.5d0
         sys=(sy(i,j,k+1)-sy(i,j,k-1))*0.5d0
         ezs=(ez(i,j,k+1)-ez(i,j,k-1))*0.5d0
         hzs=(hz(i,j,k+1)-hz(i,j,k-1))*0.5d0
         szs=(sz(i,j,k+1)-sz(i,j,k-1))*0.5d0
         exx=exe*ex(i,j,k)+exh*hx(i,j,k)+exs*sx(i,j,k)
         hxx=hxe*ex(i,j,k)+hxh*hx(i,j,k)+hxs*sx(i,j,k)
         sxx=sxe*ex(i,j,k)+sxh*hx(i,j,k)+sxs*sx(i,j,k)
         eyy=eye*ey(i,j,k)+eyh*hy(i,j,k)+eys*sy(i,j,k)
         hyy=hye*ey(i,j,k)+hyh*hy(i,j,k)+hys*sy(i,j,k)
         syy=sye*ey(i,j,k)+syh*hy(i,j,k)+sys*sy(i,j,k)
         ezz=eze*ez(i,j,k)+ezh*hz(i,j,k)+ezs*sz(i,j,k)
         hzz=hze*ez(i,j,k)+hzh*hz(i,j,k)+hzs*sz(i,j,k)
         szz=sze*ez(i,j,k)+szh*hz(i,j,k)+szs*sz(i,j,k)
         gam1(i,j,k)=exx+eyy+ezz
         gam2(i,j,k)=hxx+hyy+hzz
         gam3(i,j,k)=sxx+syy+szz
        enddo
       enddo
      enddo
c     2-D metrics of the free surface
      do j=2,jmax-1
       do i=2,imax-1
        xe=(x(i+1,j,1)-x(i-1,j,1))*0.5d0
        ye=(y(i+1,j,1)-y(i-1,j,1))*0.5d0
        xh=(x(i,j+1,1)-x(i,j-1,1))*0.5d0
        yh=(y(i,j+1,1)-y(i,j-1,1))*0.5d0
        ya=1./(xe*yh-xh*ye)
        hex(i,j)= yh*ya
        hhx(i,j)=-ye*ya
        hey(i,j)=-xh*ya
        hhy(i,j)= xe*ya
       enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
c  metset : inverse of the Jacobian matrix at (i,j,k)
c-----------------------------------------------------------------------
      subroutine metset(i,j,k,xe,ye,ze,xh,yh,zh,xs,ys,zs)
      include 'cfdship.inc'
      ya=1./(xe*yh*zs+xh*ys*ze+xs*ye*zh-xe*ys*zh-xh*ye*zs-xs*yh*ze)
      ex(i,j,k)=(yh*zs-ys*zh)*ya
      hx(i,j,k)=(ys*ze-ye*zs)*ya
      sx(i,j,k)=(ye*zh-yh*ze)*ya
      ey(i,j,k)=(xs*zh-xh*zs)*ya
      hy(i,j,k)=(xe*zs-xs*ze)*ya
      sy(i,j,k)=(xh*ze-xe*zh)*ya
      ez(i,j,k)=(xh*ys-xs*yh)*ya
      hz(i,j,k)=(xs*ye-xe*ys)*ya
      sz(i,j,k)=(xe*yh-xh*ye)*ya
      return
      end
c
c=======================================================================
c  nsv : momentum equations (predictor), symmetric SOR sweeps
c=======================================================================
      subroutine nsv
      include 'cfdship.inc'
      real*8 ucon(in,jn,kn),vcon(in,jn,kn),wcon(in,jn,kn)
c
      uconst=0.5*(1.0-cos(pi*n*dt/act))
      if (n.ge.ddt*act.or.act.eq.0.0d0) uconst=1.
      if (numrst.eq.1) uconst=1.
c
      do k=1,kmax
       do j=1,jmax
        do i=1,imax
         u2(i,j,k)=u(i,j,k)
         v2(i,j,k)=v(i,j,k)
         w2(i,j,k)=w(i,j,k)
        enddo
       enddo
      enddo
c     contravariant velocity
      do k=1,kmax
       do j=1,jmax
        do i=1,imax
         ucon(i,j,k)=u2(i,j,k)*ex(i,j,k)
     1              +v2(i,j,k)*ey(i,j,k)
     2              +w2(i,j,k)*ez(i,j,k)
         vcon(i,j,k)=u2(i,j,k)*hx(i,j,k)
     1              +v2(i,j,k)*hy(i,j,k)
     2              +w2(i,j,k)*hz(i,j,k)
         wcon(i,j,k)=u2(i,j,k)*sx(i,j,k)
     1              +v2(i,j,k)*sy(i,j,k)
     2              +w2(i,j,k)*sz(i,j,k)
        enddo
       enddo
      enddo
c
      do m=1,mmax_v
       do l=1,2
        if (l.eq.1) then
         kstart=2
         klast=kmax-1
         jstart=2
         jlast=jmax-1
         istart=2
         ilast=imax-1
         lstep=1
        else
         kstart=kmax-1
         klast=2
         jstart=jmax-1
         jlast=2
         istart=imax-1
         ilast=2
         lstep=-1
        endif
        resp=0.0d0
        do k=kstart,klast,lstep
         do j=jstart,jlast,lstep
          do i=istart,ilast,lstep
c          TVD correction where the 5-point stencil exists
           li=0
           lj=0
           lk=0
           if (nup1d.eq.0) then
            if (i.ge.3.and.i.le.imax-2) li=1
            if (j.ge.3.and.j.le.jmax-2) lj=1
            if (k.ge.3.and.k.le.kmax-2) lk=1
           endif
c          u : advection (a1, b1) and viscous (a2, b2) terms
           uem=0.5d0*(u(i+1,j,k)-u(i-1,j,k))
           uhm=0.5d0*(u(i,j+1,k)-u(i,j-1,k))
           usm=0.5d0*(u(i,j,k+1)-u(i,j,k-1))
           uep=0.5d0*(u(i+1,j,k)+u(i-1,j,k))
           uhp=0.5d0*(u(i,j+1,k)+u(i,j-1,k))
           usp=0.5d0*(u(i,j,k+1)+u(i,j,k-1))
           ueh=(u(i+1,j+1,k)-u(i+1,j-1,k)-u(i-1,j+1,k)+u(i-1,j-1,k))*0.25d0
           uhs=(u(i,j+1,k+1)-u(i,j+1,k-1)-u(i,j-1,k+1)+u(i,j-1,k-1))*0.25d0
           use=(u(i+1,j,k+1)-u(i+1,j,k-1)-u(i-1,j,k+1)+u(i-1,j,k-1))*0.25d0
           u_a1=dabs(ucon(i,j,k))
     1         +dabs(vcon(i,j,k))
     2         +dabs(wcon(i,j,k))
           u_b1=ucon(i,j,k)*uem-dabs(ucon(i,j,k))*uep
     1         +vcon(i,j,k)*uhm-dabs(vcon(i,j,k))*uhp
     2         +wcon(i,j,k)*usm-dabs(wcon(i,j,k))*usp
           if (li.eq.1) u_b1=u_b1+ucon(i,j,k)*tvdc(u(i-2,j,k),
     1      u(i-1,j,k),u(i,j,k),u(i+1,j,k),u(i+2,j,k),ucon(i,j,k))
           if (lj.eq.1) u_b1=u_b1+vcon(i,j,k)*tvdc(u(i,j-2,k),
     1      u(i,j-1,k),u(i,j,k),u(i,j+1,k),u(i,j+2,k),vcon(i,j,k))
           if (lk.eq.1) u_b1=u_b1+wcon(i,j,k)*tvdc(u(i,j,k-2),
     1      u(i,j,k-1),u(i,j,k),u(i,j,k+1),u(i,j,k+2),wcon(i,j,k))
           u_b2=
     1        2.0d0*(alp1(i,j,k)*uep+alp2(i,j,k)*uhp+alp3(i,j,k)*usp
     2              +bet1(i,j,k)*ueh+bet2(i,j,k)*uhs+bet3(i,j,k)*use)
     3              +gam1(i,j,k)*uem+gam2(i,j,k)*uhm+gam3(i,j,k)*usm
           u_a2=-2.0d0*(alp1(i,j,k)+alp2(i,j,k)+alp3(i,j,k))
c          v
           vem=0.5d0*(v(i+1,j,k)-v(i-1,j,k))
           vhm=0.5d0*(v(i,j+1,k)-v(i,j-1,k))
           vsm=0.5d0*(v(i,j,k+1)-v(i,j,k-1))
           vep=0.5d0*(v(i+1,j,k)+v(i-1,j,k))
           vhp=0.5d0*(v(i,j+1,k)+v(i,j-1,k))
           vsp=0.5d0*(v(i,j,k+1)+v(i,j,k-1))
           veh=(v(i+1,j+1,k)-v(i+1,j-1,k)-v(i-1,j+1,k)+v(i-1,j-1,k))*0.25d0
           vhs=(v(i,j+1,k+1)-v(i,j+1,k-1)-v(i,j-1,k+1)+v(i,j-1,k-1))*0.25d0
           vse=(v(i+1,j,k+1)-v(i+1,j,k-1)-v(i-1,j,k+1)+v(i-1,j,k-1))*0.25d0
           v_a1=dabs(ucon(i,j,k))
     1         +dabs(vcon(i,j,k))
     2         +dabs(wcon(i,j,k))
           v_b1=ucon(i,j,k)*vem-dabs(ucon(i,j,k))*vep
     1         +vcon(i,j,k)*vhm-dabs(vcon(i,j,k))*vhp
     2         +wcon(i,j,k)*vsm-dabs(wcon(i,j,k))*vsp
           if (li.eq.1) v_b1=v_b1+ucon(i,j,k)*tvdc(v(i-2,j,k),
     1      v(i-1,j,k),v(i,j,k),v(i+1,j,k),v(i+2,j,k),ucon(i,j,k))
           if (lj.eq.1) v_b1=v_b1+vcon(i,j,k)*tvdc(v(i,j-2,k),
     1      v(i,j-1,k),v(i,j,k),v(i,j+1,k),v(i,j+2,k),vcon(i,j,k))
           if (lk.eq.1) v_b1=v_b1+wcon(i,j,k)*tvdc(v(i,j,k-2),
     1      v(i,j,k-1),v(i,j,k),v(i,j,k+1),v(i,j,k+2),wcon(i,j,k))
           v_b2=
     1        2.0d0*(alp1(i,j,k)*vep+alp2(i,j,k)*vhp+alp3(i,j,k)*vsp
     2              +bet1(i,j,k)*veh+bet2(i,j,k)*vhs+bet3(i,j,k)*vse)
     3              +gam1(i,j,k)*vem+gam2(i,j,k)*vhm+gam3(i,j,k)*vsm
           v_a2=u_a2
c          w
           wem=0.5d0*(w(i+1,j,k)-w(i-1,j,k))
           whm=0.5d0*(w(i,j+1,k)-w(i,j-1,k))
           wsm=0.5d0*(w(i,j,k+1)-w(i,j,k-1))
           wep=0.5d0*(w(i+1,j,k)+w(i-1,j,k))
           whp=0.5d0*(w(i,j+1,k)+w(i,j-1,k))
           wsp=0.5d0*(w(i,j,k+1)+w(i,j,k-1))
           weh=(w(i+1,j+1,k)-w(i+1,j-1,k)-w(i-1,j+1,k)+w(i-1,j-1,k))*0.25d0
           whs=(w(i,j+1,k+1)-w(i,j+1,k-1)-w(i,j-1,k+1)+w(i,j-1,k-1))*0.25d0
           wse=(w(i+1,j,k+1)-w(i+1,j,k-1)-w(i-1,j,k+1)+w(i-1,j,k-1))*0.25d0
           w_a1=dabs(ucon(i,j,k))
     1         +dabs(vcon(i,j,k))
     2         +dabs(wcon(i,j,k))
           w_b1=ucon(i,j,k)*wem-dabs(ucon(i,j,k))*wep
     1         +vcon(i,j,k)*whm-dabs(vcon(i,j,k))*whp
     2         +wcon(i,j,k)*wsm-dabs(wcon(i,j,k))*wsp
           if (li.eq.1) w_b1=w_b1+ucon(i,j,k)*tvdc(w(i-2,j,k),
     1      w(i-1,j,k),w(i,j,k),w(i+1,j,k),w(i+2,j,k),ucon(i,j,k))
           if (lj.eq.1) w_b1=w_b1+vcon(i,j,k)*tvdc(w(i,j-2,k),
     1      w(i,j-1,k),w(i,j,k),w(i,j+1,k),w(i,j+2,k),vcon(i,j,k))
           if (lk.eq.1) w_b1=w_b1+wcon(i,j,k)*tvdc(w(i,j,k-2),
     1      w(i,j,k-1),w(i,j,k),w(i,j,k+1),w(i,j,k+2),wcon(i,j,k))
           w_b2=
     1        2.0d0*(alp1(i,j,k)*wep+alp2(i,j,k)*whp+alp3(i,j,k)*wsp
     1              +bet1(i,j,k)*weh+bet2(i,j,k)*whs+bet3(i,j,k)*wse)
     1              +gam1(i,j,k)*wem+gam2(i,j,k)*whm+gam3(i,j,k)*wsm
           w_a2=u_a2
c          Reynolds stress: nu_t*Lap(u) with the viscous term (veff),
c          grad(nu_t).(grad u + grad u^T) explicit (b3)
           veff=vis
           if (num_turb.eq.1) then
            veff=vis+ut(i,j,k)
            ux=ex(i,j,k)*uem+hx(i,j,k)*uhm+sx(i,j,k)*usm
            uy=ey(i,j,k)*uem+hy(i,j,k)*uhm+sy(i,j,k)*usm
            uz=ez(i,j,k)*uem+hz(i,j,k)*uhm+sz(i,j,k)*usm
            vx=ex(i,j,k)*vem+hx(i,j,k)*vhm+sx(i,j,k)*vsm
            vy=ey(i,j,k)*vem+hy(i,j,k)*vhm+sy(i,j,k)*vsm
            vz=ez(i,j,k)*vem+hz(i,j,k)*vhm+sz(i,j,k)*vsm
            wx=ex(i,j,k)*wem+hx(i,j,k)*whm+sx(i,j,k)*wsm
            wy=ey(i,j,k)*wem+hy(i,j,k)*whm+sy(i,j,k)*wsm
            wz=ez(i,j,k)*wem+hz(i,j,k)*whm+sz(i,j,k)*wsm
            ute=(ut(i+1,j,k)-ut(i-1,j,k))*0.5d0
            uth=(ut(i,j+1,k)-ut(i,j-1,k))*0.5d0
            uts=(ut(i,j,k+1)-ut(i,j,k-1))*0.5d0
            utx=ex(i,j,k)*ute+hx(i,j,k)*uth+sx(i,j,k)*uts
            uty=ey(i,j,k)*ute+hy(i,j,k)*uth+sy(i,j,k)*uts
            utz=ez(i,j,k)*ute+hz(i,j,k)*uth+sz(i,j,k)*uts
            u_b3=utx*2.0d0*ux+uty*(uy+vx)+utz*(uz+wx)
            v_b3=utx*(vx+uy)+uty*2.0d0*vy+utz*(vz+wy)
            w_b3=utx*(wx+uz)+uty*(wy+vz)+utz*2.0d0*wz
           else
            u_b3=0.0d0
            v_b3=0.0d0
            w_b3=0.0d0
           endif
c          pressure gradient of the previous step
           pe=(p(i+1,j,k)-p(i-1,j,k))*0.5d0
           ph=(p(i,j+1,k)-p(i,j-1,k))*0.5d0
           ps=(p(i,j,k+1)-p(i,j,k-1))*0.5d0
           u_b1=u_b1+ex(i,j,k)*pe+hx(i,j,k)*ph+sx(i,j,k)*ps
           v_b1=v_b1+ey(i,j,k)*pe+hy(i,j,k)*ph+sy(i,j,k)*ps
           w_b1=w_b1+ez(i,j,k)*pe+hz(i,j,k)*ph+sz(i,j,k)*ps
c          implicit update
           uden=1.+(u_a1-u_a2*veff)*dt
           vden=1.+(v_a1-v_a2*veff)*dt
           wden=1.+(w_a1-w_a2*veff)*dt
           spu=(u2(i,j,k)+(-u_b1+veff*u_b2+u_b3)*dt)/uden-u(i,j,k)
           spv=(v2(i,j,k)+(-v_b1+veff*v_b2+v_b3)*dt)/vden-v(i,j,k)
           spw=(w2(i,j,k)+(-w_b1+veff*w_b2+w_b3)*dt)/wden-w(i,j,k)
           resp=resp+spu**2+spv**2+spw**2
           u(i,j,k)=u(i,j,k)+acu*spu
           v(i,j,k)=v(i,j,k)+acu*spv
           w(i,j,k)=w(i,j,k)+acu*spw
          enddo
         enddo
        enddo
       enddo
       call bound
       dqave=dsqrt(resp/(dble(imax)*dble(jmax)*dble(kmax)))*ddt
      enddo
      if (mod(n,100).eq.0) print *,n,dqave
      return
      end
c
c=======================================================================
c  pressure : pressure equation (incremental form + Rhie-Chow term),
c             line SOR along j, velocity correction
c=======================================================================
      subroutine pressure
      include 'cfdship.inc'
c
      do mm=1,mmax_c
c      right hand side: div(u*)/dt + L p^n (+ Rhie-Chow term)
       do k=2,kmax-1
        do j=2,jmax-1
         do i=2,imax-1
          ue=(u(i+1,j,k)-u(i-1,j,k))*0.5d0
          uh=(u(i,j+1,k)-u(i,j-1,k))*0.5d0
          us=(u(i,j,k+1)-u(i,j,k-1))*0.5d0
          ve=(v(i+1,j,k)-v(i-1,j,k))*0.5d0
          vh=(v(i,j+1,k)-v(i,j-1,k))*0.5d0
          vs=(v(i,j,k+1)-v(i,j,k-1))*0.5d0
          we=(w(i+1,j,k)-w(i-1,j,k))*0.5d0
          wh=(w(i,j+1,k)-w(i,j-1,k))*0.5d0
          ws=(w(i,j,k+1)-w(i,j,k-1))*0.5d0
          div=(ex(i,j,k)*ue+hx(i,j,k)*uh+sx(i,j,k)*us)
     1       +(ey(i,j,k)*ve+hy(i,j,k)*vh+sy(i,j,k)*vs)
     2       +(ez(i,j,k)*we+hz(i,j,k)*wh+sz(i,j,k)*ws)
          dp(i,j,k)=div*ddt
         enddo
        enddo
       enddo
       do k=2,kmax-1
        do j=2,jmax-1
         do i=2,imax-1
          pem=(p(i+1,j,k)-p(i-1,j,k))*0.5d0
          phm=(p(i,j+1,k)-p(i,j-1,k))*0.5d0
          psm=(p(i,j,k+1)-p(i,j,k-1))*0.5d0
          pep=(p(i+1,j,k)+p(i-1,j,k))*0.5d0
          php=(p(i,j+1,k)+p(i,j-1,k))*0.5d0
          psp=(p(i,j,k+1)+p(i,j,k-1))*0.5d0
          peh=(p(i+1,j+1,k)-p(i+1,j-1,k)
     1       -p(i-1,j+1,k)+p(i-1,j-1,k))*0.25d0
          phs=(p(i,j+1,k+1)-p(i,j+1,k-1)
     1       -p(i,j-1,k+1)+p(i,j-1,k-1))*0.25d0
          pse=(p(i+1,j,k+1)-p(i+1,j,k-1)
     1       -p(i-1,j,k+1)+p(i-1,j,k-1))*0.25d0
          dp(i,j,k)=dp(i,j,k)
     1     -2.0d0*(alp1(i,j,k)+alp2(i,j,k)+alp3(i,j,k))*p(i,j,k)
     2     +2.0d0*(alp1(i,j,k)*pep+alp2(i,j,k)*php+alp3(i,j,k)*psp
     3            +bet1(i,j,k)*peh+bet2(i,j,k)*phs+bet3(i,j,k)*pse)
     4            +gam1(i,j,k)*pem+gam2(i,j,k)*phm+gam3(i,j,k)*psm
          p0=p(i,j,k)
          if (i.ge.3.and.i.le.imax-2) dp(i,j,k)=dp(i,j,k)+crc*alp1(i,j,k)
     1      *(0.25d0*(p(i+2,j,k)-2.0d0*p0+p(i-2,j,k))
     2           -(p(i+1,j,k)-2.0d0*p0+p(i-1,j,k)))
          if (j.ge.3.and.j.le.jmax-2) dp(i,j,k)=dp(i,j,k)+crc*alp2(i,j,k)
     1      *(0.25d0*(p(i,j+2,k)-2.0d0*p0+p(i,j-2,k))
     2           -(p(i,j+1,k)-2.0d0*p0+p(i,j-1,k)))
          if (k.ge.3.and.k.le.kmax-2) dp(i,j,k)=dp(i,j,k)+crc*alp3(i,j,k)
     1      *(0.25d0*(p(i,j,k+2)-2.0d0*p0+p(i,j,k-2))
     2           -(p(i,j,k+1)-2.0d0*p0+p(i,j,k-1)))
         enddo
        enddo
       enddo
c      free surface: dynamic condition p = h/Fn**2
       if (num_fs.eq.1) then
        do j=1,jmax
         do i=1,imax
          qp(i,j,1)=h(i,j,1)*fdnsi
         enddo
        enddo
       endif
c      line SOR, forward and backward sweeps
       do m=1,mmax_p
        resp=0.0d0
        do l=1,2
         if (l.eq.1) then
          kstart=2
          klast=kmax-1
          jstart=2
          jlast=jmax-1
          istart=2
          ilast=imax-1
          lstep=1
         else
          kstart=kmax-1
          klast=2
          jstart=jmax-1
          jlast=2
          istart=imax-1
          ilast=2
          lstep=-1
         endif
         call qpbound
         call qpline(lstep,resp)
        enddo
        call qpbound
        respois=dsqrt(resp/(2.0d0*dble(imax)*dble(jmax)*dble(kmax)))
       enddo
c      velocity correction u = u* - dt grad(p^(n+1)-p^n)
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
c      pressure update (inner points; boundaries in bound)
       do k=1,kmax
        do j=1,jmax
         do i=1,imax
          if (i.gt.1.and.i.lt.imax.and.j.gt.1.and.j.lt.jmax.and.
     1        k.gt.1.and.k.lt.kmax) p(i,j,k)=qp(i,j,k)
         enddo
        enddo
       enddo
       call bound
      enddo
      return
      end
c
c=======================================================================
c  fsc : wave height h from the kinematic condition (k=1),
c        h in the hull boundary layer, lid
c=======================================================================
      subroutine fsc
      include 'cfdship.inc'
      dimension hucon(in,jn),hvcon(in,jn),hold(in,jn),jg(in)
c
c     hull boundary layer on the fore half of the hull: h of the nodes
c     between the hull and the edge (y+ = 150) = h at the edge jg(i)
      do i=1,imax
       jg(i)=1
      enddo
      xfp=0.0d0
      ifp=0
      xap=0.0d0
      do i=2,imax-1
       do l=1,lmax
        if (numbd(l,1).eq.0.and.numbd(l,4).le.1.and.numbd(l,6).le.1
     1      .and.numbd(l,2).le.i.and.i.le.numbd(l,3)) then
         if (ifp.eq.0) then
          ifp=i
          xfp=x(i,1,1)
         endif
         xap=x(i,1,1)
        endif
       enddo
      enddo
      do i=2,imax-1
       ihull=0
       do l=1,lmax
        if (numbd(l,1).eq.0.and.numbd(l,4).le.1.and.numbd(l,6).le.1
     1      .and.numbd(l,2).le.i.and.i.le.numbd(l,3)) ihull=1
       enddo
       if (ihull.eq.1) then
        d2=dsqrt((x(i,2,1)-x(i,1,1))**2+(y(i,2,1)-y(i,1,1))**2
     1    +(z(i,2,1)-z(i,1,1))**2)
        q2=dsqrt(u(i,2,1)**2+v(i,2,1)**2+w(i,2,1)**2)
        utau=0.02d0*uconst
        if (d2.gt.1.0d-15) utau=max(dsqrt(vis*q2/d2),utau)
        dl=150.0d0*vis/utau
        je=0
        do j=2,jmax-1
         if (je.eq.0) then
          dd=dsqrt((x(i,j,1)-x(i,1,1))**2+(y(i,j,1)-y(i,1,1))**2)
          if (dd.ge.dl) je=j
         endif
        enddo
        if (je.eq.0) je=1
        if (x(i,1,1)-xfp.gt.0.5d0*(xap-xfp)+1.0d-12) je=1
        jg(i)=je
       endif
      enddo
c
      do j=1,jmax
       do i=1,imax
        hold(i,j)=h(i,j,1)
       enddo
      enddo
      jd=jmax-ndamp
      id=imax-ndampi
      do j=2,jmax-1
       do i=2,imax-1
        hucon(i,j)=u(i,j,1)*hex(i,j)+v(i,j,1)*hey(i,j)
        hvcon(i,j)=u(i,j,1)*hhx(i,j)+v(i,j,1)*hhy(i,j)
       enddo
      enddo
c
      do m=1,mmaxf
       do l=1,2
        if (l.eq.1) then
         jstart=2
         jlast=jmax-1
         istart=2
         ilast=imax-1
         lstep=1
        else
         jstart=jmax-1
         jlast=2
         istart=imax-1
         ilast=2
         lstep=-1
        endif
        k=1
        do j=jstart,jlast,lstep
         do i=istart,ilast,lstep
          h(i,1,1)=h(i,2,1)
          h(i,jmax,1)=0.0d0
          h(1,j,1)=h(2,j,1)
          h(imax,j,1)=h(imax-1,j,1)
          if (khmin.eq.1) then
           if (ihmin.le.i.and.i.le.ihmax.and.jhmin.le.1) h(i,1,1)=0.0d0
           if (ihmin.le.1.and.jhmin.le.j.and.j.le.jhmax) h(1,j,1)=0.0d0
           if (ihmax.ge.imax.and.jhmin.le.j.and.j.le.jhmax)
     1       h(imax,j,1)=0.0d0
          endif
c         advection: 1st-order upwind + TVD correction
          hem=0.5d0*(h(i+1,j,k)-h(i-1,j,k))
          hhm=0.5d0*(h(i,j+1,k)-h(i,j-1,k))
          hep=0.5d0*(h(i+1,j,k)+h(i-1,j,k))
          hhp=0.5d0*(h(i,j+1,k)+h(i,j-1,k))
          h_a1=dabs(hucon(i,j))
     1        +dabs(hvcon(i,j))
          h_b1=hucon(i,j)*hem-dabs(hucon(i,j))*hep
     1        +hvcon(i,j)*hhm-dabs(hvcon(i,j))*hhp
          if (nup1d.eq.0) then
           if (i.ge.3.and.i.le.imax-2) h_b1=h_b1+hucon(i,j)*tvdc(
     1      h(i-2,j,k),h(i-1,j,k),h(i,j,k),h(i+1,j,k),h(i+2,j,k),
     2      hucon(i,j))
           if (j.ge.3.and.j.le.jmax-2) h_b1=h_b1+hvcon(i,j)*tvdc(
     1      h(i,j-2,k),h(i,j-1,k),h(i,j,k),h(i,j+1,k),h(i,j+2,k),
     2      hvcon(i,j))
          endif
          h_b1=h_b1+w(i,j,1)
c         damping beach near j=jmax and i=imax
          dmp=0.0d0
          if (ndamp.gt.0.and.j.gt.jd) dmp=cdamp*(dble(j-jd)/dble(ndamp))**2
          if (ndampi.gt.0.and.i.gt.id) dmp=max(dmp,
     1      cdamp*(dble(i-id)/dble(ndampi))**2)
          hden=1.+(h_a1+dmp)*dt
          sph=(hold(i,j)-h_b1*dt)/hden-h(i,j,k)
          h(i,j,k)=h(i,j,k)+acf*sph
         enddo
        enddo
        do i=2,imax-1
         do j=2,jg(i)-1
          h(i,j,1)=h(i,jg(i),1)
         enddo
        enddo
        do i=1,imax
         h(i,1,1)=h(i,2,1)
         h(i,jmax,1)=0.0d0
        enddo
        do j=1,jmax
         h(1,j,1)=h(2,j,1)
         h(imax,j,1)=h(imax-1,j,1)
        enddo
        do k=khmin,khmax
         do j=jhmin,jhmax
          do i=ihmin,ihmax
           h(i,j,k)=0.0d0
          enddo
         enddo
        enddo
       enddo
      enddo
      h(1,1,1)=h(2,2,1)
      h(1,jmax,1)=h(2,jmax-1,1)
      h(imax,1,1)=h(imax-1,2,1)
      h(imax,jmax,1)=h(imax-1,jmax-1,1)
c     lid (fixed-grid part only): wetted when h reaches hlid
      if (nlid.gt.0) then
       do j=1,jmax
        do i=1,imax
         if (klid(i,j).ge.1) then
          if (nmovg.eq.10.and.wsec(i).lt.1.0d-6) then
           if (klid(i,j).eq.1.and.h(i,j,1).gt.hlid(i,j)) klid(i,j)=2
           if (klid(i,j).eq.2) h(i,j,1)=hlid(i,j)
          else
           klid(i,j)=1
          endif
         endif
        enddo
       enddo
      endif
      return
      end
c
c=======================================================================
c  bound : boundary conditions of u, v, w and p
c    box types  0 no-slip wall, 1 inlet, 2/3/4 exit (i/j/k max),
c    5-10 symmetry, 11 free surface, 12-17 Neumann, 18/19 symmetry
c    (O-type grid), 21 moving wall
c=======================================================================
      subroutine bound
      include 'cfdship.inc'
c
      do l=1,lmax
       do k=numbd(l,6),numbd(l,7)
        do j=numbd(l,4),numbd(l,5)
         do i=numbd(l,2),numbd(l,3)
          nt=numbd(l,1)
          if (nt.eq.0) then
           u(i,j,k)=0.0d0
           v(i,j,k)=0.0d0
           w(i,j,k)=0.0d0
          elseif (nt.eq.1) then
           u(i,j,k)=uconst
           v(i,j,k)=0.0d0
           w(i,j,k)=0.0d0
          elseif (nt.eq.2) then
           u(i,j,k)=u(i-1,j,k)
           v(i,j,k)=0.0d0
           w(i,j,k)=0.0d0
          elseif (nt.eq.3) then
           u(i,j,k)=u(i,j-1,k)
           v(i,j,k)=0.0d0
           w(i,j,k)=0.0d0
          elseif (nt.eq.4) then
           u(i,j,k)=u(i,j,k-1)
           v(i,j,k)=0.0d0
           w(i,j,k)=0.0d0
          elseif (nt.eq.5) then
           u(i,j,k)=u(i,j,k+1)
           v(i,j,k)=v(i,j,k+1)
           w(i,j,k)=0.0d0
          elseif (nt.eq.6) then
           u(i,j,k)=u(i,j,k-1)
           v(i,j,k)=v(i,j,k-1)
           w(i,j,k)=0.0d0
          elseif (nt.eq.7) then
           u(i,j,k)=0.0d0
           v(i,j,k)=v(i+1,j,k)
           w(i,j,k)=w(i+1,j,k)
          elseif (nt.eq.8) then
           u(i,j,k)=0.0d0
           v(i,j,k)=v(i-1,j,k)
           w(i,j,k)=w(i-1,j,k)
          elseif (nt.eq.9) then
           u(i,j,k)=u(i,j+1,k)
           v(i,j,k)=0.0d0
           w(i,j,k)=w(i,j+1,k)
          elseif (nt.eq.10) then
           u(i,j,k)=u(i,j-1,k)
           v(i,j,k)=0.0d0
           w(i,j,k)=w(i,j-1,k)
          elseif (nt.eq.11) then
c          free surface: linear extrapolation from k+1, k+2
c          (copy on the fixed-grid part, wsec = 0)
           u(i,j,k)=u(i,j,k+1)
           v(i,j,k)=v(i,j,k+1)
           w(i,j,k)=w(i,j,k+1)
           if (k+2.le.kmax) then
            d12=dsqrt((x(i,j,k+1)-x(i,j,k))**2+(y(i,j,k+1)-y(i,j,k))**2
     1        +(z(i,j,k+1)-z(i,j,k))**2)
            d23=dsqrt((x(i,j,k+2)-x(i,j,k+1))**2+(y(i,j,k+2)-y(i,j,k+1))**2
     1        +(z(i,j,k+2)-z(i,j,k+1))**2)
            if (d23.gt.1.0d-12) then
             r=d12/d23
             if (nmovg.eq.10) r=r*wsec(i)
             u(i,j,k)=u(i,j,k+1)+(u(i,j,k+1)-u(i,j,k+2))*r
             v(i,j,k)=v(i,j,k+1)+(v(i,j,k+1)-v(i,j,k+2))*r
             w(i,j,k)=w(i,j,k+1)+(w(i,j,k+1)-w(i,j,k+2))*r
            endif
           endif
          elseif (nt.eq.12) then
           u(i,j,k)=u(i,j,k+1)
           v(i,j,k)=v(i,j,k+1)
           w(i,j,k)=w(i,j,k+1)
          elseif (nt.eq.13) then
           u(i,j,k)=u(i,j,k-1)
           v(i,j,k)=v(i,j,k-1)
           w(i,j,k)=w(i,j,k-1)
          elseif (nt.eq.14) then
           u(i,j,k)=u(i+1,j,k)
           v(i,j,k)=v(i+1,j,k)
           w(i,j,k)=w(i+1,j,k)
          elseif (nt.eq.15) then
           u(i,j,k)=u(i-1,j,k)
           v(i,j,k)=v(i-1,j,k)
           w(i,j,k)=w(i-1,j,k)
          elseif (nt.eq.16) then
           u(i,j,k)=u(i,j+1,k)
           v(i,j,k)=v(i,j+1,k)
           w(i,j,k)=w(i,j+1,k)
          elseif (nt.eq.17) then
           u(i,j,k)=u(i,j-1,k)
           v(i,j,k)=v(i,j-1,k)
           w(i,j,k)=w(i,j-1,k)
          elseif (nt.eq.18) then
           u(i,j,k)=u(i+1,j,k)
           v(i,j,k)=0.0d0
           w(i,j,k)=w(i+1,j,k)
          elseif (nt.eq.19) then
           u(i,j,k)=u(i-1,j,k)
           v(i,j,k)=0.0d0
           w(i,j,k)=w(i-1,j,k)
          elseif (nt.eq.21) then
           u(i,j,k)=uconst
           v(i,j,k)=0.0d0
           w(i,j,k)=0.0d0
          else
           u(i,j,k)=u(i,j,k+1)
           v(i,j,k)=v(i,j,k+1)
           w(i,j,k)=w(i,j,k+1)
          endif
         enddo
        enddo
       enddo
      enddo
c     wetted lid: slip, w = 0
      if (nlid.gt.0) then
       do j=2,jmax-1
        do i=2,imax-1
         if (klid(i,j).eq.2) then
          u(i,j,1)=u(i,j,2)
          v(i,j,1)=v(i,j,2)
          w(i,j,1)=0.0d0
         endif
        enddo
       enddo
      endif
c     pressure
      do k=1,kmax
       do j=1,jmax
        p(1,j,k)=p(2,j,k)
        p(imax,j,k)=p(imax-1,j,k)
       enddo
      enddo
      do k=1,kmax
       do i=1,imax
        p(i,1,k)=p(i,2,k)
        p(i,jmax,k)=p(i,jmax-1,k)
       enddo
      enddo
      do j=1,jmax
       do i=1,imax
        if (num_fs.eq.1) then
         p(i,j,1)=h(i,j,1)*fdnsi
         if (nlid.gt.0) then
          if (klid(i,j).eq.2) p(i,j,1)=p(i,j,2)
         endif
        else
         p(i,j,1)=p(i,j,2)
        endif
        p(i,j,kmax)=p(i,j,kmax-1)
       enddo
      enddo
      do k=kmin_p,kmax_p
       if (k.eq.1.and.num_fs.eq.1) cycle
       do j=jmin_p,jmax_p
        do i=imin_p,imax_p
         p(i,j,k)=0.0d0
        enddo
       enddo
      enddo
      return
      end
c
c=======================================================================
c  bl : Baldwin-Lomax model on the j=1 walls
c=======================================================================
      subroutine bl
      include 'cfdship.inc'
      dimension ydis(jn),vol(jn),yp(jn)
c
      apls=26.0d0
      ccp=1.6d0
      ckleb=0.3d0
      cwk=0.25d0
      cmutm=14.0d0
      ckarman=0.4d0
      acof=0.0168d0
      re=1.0d0/vis
c
      do k=1,kmax
       do j=1,jmax
        do i=1,imax
         ut(i,j,k)=0.0d0
        enddo
       enddo
      enddo
c
      nwall=0
      do l=1,lmax
       if (numbd(l,1).eq.0.and.numbd(l,4).eq.1.and.numbd(l,5).eq.1)
     1   nwall=1
      enddo
      if (nwall.eq.1) then
       jwl=1
       jnw=2
       do k=2,kmax-1
        do i=2,imax-1
c        inside a wall box: near-wall damping
         inw=0
         do lb=1,lmax
          if (numbd(lb,1).eq.0.and.
     1        numbd(lb,4).eq.1.and.numbd(lb,5).eq.1
     1        .and.i.ge.numbd(lb,2).and.i.le.numbd(lb,3)
     2        .and.k.ge.numbd(lb,6).and.k.le.numbd(lb,7)) inw=1
         enddo
c        wall distance: projection on the wall normal
         wtx=x(i+1,jwl,k)-x(i-1,jwl,k)
         wty=y(i+1,jwl,k)-y(i-1,jwl,k)
         wtz=z(i+1,jwl,k)-z(i-1,jwl,k)
         wsx=x(i,jwl,k+1)-x(i,jwl,k-1)
         wsy=y(i,jwl,k+1)-y(i,jwl,k-1)
         wsz=z(i,jwl,k+1)-z(i,jwl,k-1)
         wnx=wty*wsz-wtz*wsy
         wny=wtz*wsx-wtx*wsz
         wnz=wtx*wsy-wty*wsx
         wnn=dsqrt(wnx**2+wny**2+wnz**2)
         if (wnn.gt.1.0d-30) then
          wnx=wnx/wnn
          wny=wny/wnn
          wnz=wnz/wnn
         endif
         do j=2,jmax-1
          ydis(j)=
     1      dsqrt((y(i,j,k)-y(i,jwl,k))**2+(x(i,j,k)-x(i,jwl,k))**2
     2           +(z(i,j,k)-z(i,jwl,k))**2)
          if (wnn.gt.1.0d-30) then
           dproj=dabs((x(i,j,k)-x(i,jwl,k))*wnx+(y(i,j,k)-y(i,jwl,k))*wny
     1               +(z(i,j,k)-z(i,jwl,k))*wnz)
           if (dproj.gt.1.0d-12) ydis(j)=dproj
          endif
          uv=dsqrt(u(i,jnw,k)**2+v(i,jnw,k)**2+w(i,jnw,k)**2)
          tw=dsqrt(vis*dabs(uv)/ydis(jnw))
          yp(j)=tw*ydis(j)*re
c         vorticity magnitude
          ue=0.5d0*(u(i+1,j,k)-u(i-1,j,k))
          uh=0.5d0*(u(i,j+1,k)-u(i,j-1,k))
          us=0.5d0*(u(i,j,k+1)-u(i,j,k-1))
          ve=0.5d0*(v(i+1,j,k)-v(i-1,j,k))
          vh=0.5d0*(v(i,j+1,k)-v(i,j-1,k))
          vs=0.5d0*(v(i,j,k+1)-v(i,j,k-1))
          we=0.5d0*(w(i+1,j,k)-w(i-1,j,k))
          wh=0.5d0*(w(i,j+1,k)-w(i,j-1,k))
          ws=0.5d0*(w(i,j,k+1)-w(i,j,k-1))
          vol(j)=dsqrt((ue*ey(i,j,k)+uh*hy(i,j,k)+us*sy(i,j,k)
     1                 -ve*ex(i,j,k)-vh*hx(i,j,k)-vs*sx(i,j,k))**2
     2                +(ue*ez(i,j,k)+uh*hz(i,j,k)+us*sz(i,j,k)
     3                 -we*ex(i,j,k)-wh*hx(i,j,k)-ws*sx(i,j,k))**2
     4                +(we*ey(i,j,k)+wh*hy(i,j,k)+ws*sy(i,j,k)
     5                 -ve*ez(i,j,k)-vh*hz(i,j,k)-vs*sz(i,j,k))**2)
         enddo
         umax=0.0
         umin=100.0
         do j=2,jmax-1
          utot=dsqrt(u(i,j,k)**2+v(i,j,k)**2+w(i,j,k)**2)
          if (umax.lt.utot) umax=utot
          if (utot.lt.umin) umin=utot
         enddo
         udif=umax-umin
         fmax=1.0e-20
         ymax=ydis(jmax-1)
         do j=2,jmax-1
          if (inw.eq.1) then
           fy=ydis(j)*dabs(vol(j))*(1.0d0-dexp(-yp(j)/apls))
          else
           fy=ydis(j)*dabs(vol(j))
          endif
          if (fmax.lt.fy) then
           fmax=fy
           ymax=ydis(j)
          endif
         enddo
c        inner and outer eddy viscosity, crossover
         infrag=1
         do j=2,jmax-1
          fwake=min(ymax*fmax,cwk*ymax*udif**2/fmax)
          fkleb=1.0d0/(1.0d0+5.5d0*(ckleb*ydis(j)/ymax)**6)
          utout=acof*ccp*fwake*fkleb
          blendl=ckarman*ydis(j)*(1.0d0-dexp(-yp(j)/apls))
          utin=blendl**2*dabs(vol(j))
          if (utin .le.utout .and.infrag.eq.1) ut(i,j,k)=utin
          if (utout.le.utin  .and.infrag.eq.1) infrag=0
          if (infrag.eq.0) ut(i,j,k)=utout
         enddo
         if (num_intg.eq.1) then
          cinf=cmutm*vis
          vismax=0.0d0
          do j=2,jmax-1
           if (vismax.lt.ut(i,j,k)) vismax=ut(i,j,k)
          enddo
          if (vismax.lt.cinf) then
           do j=2,jmax-1
            ut(i,j,k)=0.0d0
           enddo
          endif
         endif
        enddo
       enddo
      endif
c     boundary values (nu_t = 0 on the walls)
      do k=1,kmax
       do j=1,jmax
        ut(1,j,k)=ut(2,j,k)
        ut(imax,j,k)=ut(imax-1,j,k)
       enddo
      enddo
      do k=1,kmax
       do i=1,imax
        ut(i,1,k)=ut(i,2,k)
        do l=1,lmax
         if (numbd(l,1).eq.0.and.numbd(l,4).eq.1
     1      .and.numbd(l,5).eq.1.and.i.ge.numbd(l,2).and.i.le.numbd(l,3)
     2      .and.k.ge.numbd(l,6).and.k.le.numbd(l,7)) ut(i,1,k)=0.0d0
        enddo
        ut(i,jmax,k)=ut(i,jmax-1,k)
       enddo
      enddo
      do j=1,jmax
       do i=1,imax
        ut(i,j,1)=ut(i,j,2)
        ut(i,j,kmax)=ut(i,j,kmax-1)
       enddo
      enddo
      return
      end
c
c=======================================================================
c  resistance : friction and pressure resistance on the j=1 walls
c    S = wetted area of the rest grid; with the moving grid the total
c    pressure p + z/Fn**2 is integrated on the moved hull minus its
c    hydrostatic part on the rest hull; on the fixed-grid part the
c    linear water-line term -(h**2/2Fn**2) n_x dl is added
c=======================================================================
      subroutine resistance
      include 'cfdship.inc'
c
      area0=0.0d0
      cphm=0.0d0
      cfm=0.0d0
      area=0.0d0
      cpm=0.0d0
      cpwm=0.0d0
      do 7000 l=1,lmax
       if (numbd(l,1).eq.0.and.numbd(l,4).eq.1.and.numbd(l,5).eq.1) then
        iws=numbd(l,2)
        iwp=numbd(l,3)
        kws=numbd(l,6)
        kwp=numbd(l,7)
       else
        goto 7000
       endif
c      friction
       do k=kws,kwp-1
        do i=iws,iwp-1
         vecAx=x(i+1,1,k+1)-x(i,1,k)
         vecAy=y(i+1,1,k+1)-y(i,1,k)
         vecAz=z(i+1,1,k+1)-z(i,1,k)
         vecBx=x(i,1,k+1)-x(i+1,1,k)
         vecBy=y(i,1,k+1)-y(i+1,1,k)
         vecBz=z(i,1,k+1)-z(i+1,1,k)
         vecEx=vecAy*vecBz-vecAz*vecBy
         vecEy=vecAz*vecBx-vecAx*vecBz
         vecEz=vecAx*vecBy-vecAy*vecBx
         area_d=0.5d0*dsqrt(vecEx**2+vecEy**2+vecEz**2)
         disinv=2.0d0*area_d/dabs((x(i,2,k)-x(i,1,k))*vecEx
     1         +(y(i,2,k)-y(i,1,k))*vecEy+(z(i,2,k)-z(i,1,k))*vecEz)
         ucv=u(i,2,k)*ex(i,2,k)+v(i,2,k)*ey(i,2,k)+w(i,2,k)*ez(i,2,k)
         wcv=u(i,2,k)*sx(i,2,k)+v(i,2,k)*sy(i,2,k)+w(i,2,k)*sz(i,2,k)
         cfcv_e=2.0d0*ucv*disinv*area_d*vis
         cfcv_s=2.0d0*wcv*disinv*area_d*vis
         xe=(x(i+1,2,k)-x(i-1,2,k))*0.5d0
         if (k.eq.1) then
          xs=x(i,2,k+1)-x(i,2,k)
         else
          xs=(x(i,2,k+1)-x(i,2,k-1))*0.5d0
         endif
         cfm=cfm+(cfcv_e*xe+cfcv_s*xs)
         area=area+area_d
         if (nmovg.ge.1) then
          a0x=x0(i+1,1,k+1)-x0(i,1,k)
          a0y=y0(i+1,1,k+1)-y0(i,1,k)
          a0z=z0(i+1,1,k+1)-z0(i,1,k)
          b0x=x0(i,1,k+1)-x0(i+1,1,k)
          b0y=y0(i,1,k+1)-y0(i+1,1,k)
          b0z=z0(i,1,k+1)-z0(i+1,1,k)
          area0=area0+0.5d0*dsqrt((a0y*b0z-a0z*b0y)**2
     1      +(a0z*b0x-a0x*b0z)**2+(a0x*b0y-a0y*b0x)**2)
         endif
        enddo
       enddo
c      pressure
       do k=kws,kwp-1
        do i=iws,iwp-1
         vecAy=y(i+1,1,k+1)-y(i,1,k)
         vecAz=z(i+1,1,k+1)-z(i,1,k)
         vecBy=y(i,1,k+1)-y(i+1,1,k)
         vecBz=z(i,1,k+1)-z(i+1,1,k)
         area_yz=0.5d0*(vecAy*vecBz-vecAz*vecBy)
         presi=(p(i,1,k)+p(i+1,1,k)+p(i,1,k+1)+p(i+1,1,k+1))*0.25d0
         if (area_yz.le.0.0) then
          area_d2=-dabs(area_yz)
         else
          area_d2=dabs(area_yz)
         endif
         cpm=cpm+(area_d2*presi)
         if (nmovg.ge.1) then
          zc=(z(i,1,k)+z(i+1,1,k)+z(i,1,k+1)+z(i+1,1,k+1))*0.25d0
          a0y=y0(i+1,1,k+1)-y0(i,1,k)
          a0z=z0(i+1,1,k+1)-z0(i,1,k)
          b0y=y0(i,1,k+1)-y0(i+1,1,k)
          b0z=z0(i,1,k+1)-z0(i+1,1,k)
          area0yz=0.5d0*(a0y*b0z-a0z*b0y)
          zc0=(z0(i,1,k)+z0(i+1,1,k)+z0(i,1,k+1)+z0(i+1,1,k+1))*0.25d0
          cphm=cphm+area_d2*zc*fdnsi-area0yz*zc0*fdnsi
         endif
        enddo
       enddo
c      water-line term on the fixed-grid part (height (1-wsec)*h)
       if (num_fs.eq.1.and.nmovg.eq.10.and.kws.eq.1) then
        k=1
        do i=iws,iwp-1
         vecAy=y(i+1,1,k)-y(i,1,k)
         vecAz=z(i+1,1,k)-z(i,1,k)
         vecBy=y(i,1,k+1)-y(i,1,k)
         vecBz=z(i,1,k+1)-z(i,1,k)
         area_yz=vecAy*vecBz-vecAz*vecBy
         vecAx=x(i+1,1,k)-x(i,1,k)
         vecBx=x(i,1,k+1)-x(i,1,k)
         area_zx=vecAz*vecBx-vecAx*vecBz
         dl=dsqrt(vecAx**2+vecAy**2)
         hh=0.5d0*(((1.0d0-wsec(i))*h(i,1,1))**2
     1                        +((1.0d0-wsec(i+1))*h(i+1,1,1))**2)
         pbyh=0.5d0*hh*fdnsi*dl/dsqrt(area_yz**2+area_zx**2)
         if (area_yz.le.0.0) then
          area_d2=-dabs(area_yz)
         else
          area_d2=dabs(area_yz)
         endif
         cpm=cpm+(area_d2*pbyh)
         cpwm=cpwm+(area_d2*pbyh)
        enddo
       endif
 7000 continue
c     wetted lid: x-force -Pc dhlid/dx dA, Pc = p - hlid/Fn**2
      cplm=0.0d0
      if (nlid.gt.0) then
       do j=1,jmax-1
        do i=1,imax-1
         if (klid(i,j).eq.2.and.klid(i+1,j).eq.2.and.klid(i,j+1).eq.2
     1      .and.klid(i+1,j+1).eq.2) then
          pc=0.25d0*(p(i,j,1)+p(i+1,j,1)+p(i,j+1,1)+p(i+1,j+1,1))
          hc=0.25d0*(hlid(i,j)+hlid(i+1,j)+hlid(i,j+1)+hlid(i+1,j+1))
          pc=pc-hc*fdnsi
          dxl=0.5d0*(x(i+1,j,1)+x(i+1,j+1,1)-x(i,j,1)-x(i,j+1,1))
          dhl=0.5d0*(hlid(i+1,j)+hlid(i+1,j+1)-hlid(i,j)-hlid(i,j+1))
          a1x=x(i+1,j+1,1)-x(i,j,1)
          a1y=y(i+1,j+1,1)-y(i,j,1)
          a2x=x(i,j+1,1)-x(i+1,j,1)
          a2y=y(i,j+1,1)-y(i+1,j,1)
          dal=0.5d0*dabs(a1x*a2y-a1y*a2x)
          if (dabs(dxl).gt.1.0d-12) cplm=cplm-pc*(dhl/dxl)*dal
         endif
        enddo
       enddo
      endif
      cpm=cpm+cplm
      if (nmovg.ge.1) then
       area=area0
       cpm=cpm+cphm
      endif
      area_inv=1.0d0/area
      cf=cfm*area_inv
      cp=cpm*area_inv
      cp=2.0d0*cp
      cpwl=2.0d0*(cphm+cpwm)*area_inv
      cplid=2.0d0*cplm*area_inv
c     friction lines: ITTC-1957 and Schoenherr
      re=1.0d0/vis
      cf0itt=0.075d0/(dlog10(re)-2.0d0)**2
      c0=cf0itt
      do it=1,50
       g=0.242d0/dsqrt(c0)-dlog10(re*c0)
       dg=-0.121d0*c0**(-1.5d0)-1.0d0/(c0*dlog(10.0d0))
       c0=c0-g/dg
      enddo
      cf0sch=c0
      return
      end
c
c=======================================================================
c  output : flow field, restart data, hull surface, wave profile, report
c=======================================================================
      subroutine output
      include 'cfdship.inc'
c
      nstep=n-1
 3001 format('TITLE = "',a,'"')
 3002 format('VARIABLES= X, Y, Z, U, V, W, P, H, UT')
 3004 format(6e16.8)
 3005 format('ZONE T="Zone ',i2,'", I=',i5,',J=',i5,',K=',i5,',F=Block')
c     flow field
      open(unit=7,file='cfdship_output.tec',status='unknown')
      write(7,3001) 'output.tec'
      write(7,3002)
      call wzone(7,1,1,imax,1,jmax,1,kmax,1.0d0,0)
      close(7)
c     restart data
      open(unit=10,file='cfdship_restart.dat',status='unknown')
      write(10,*) 1,imax,jmax,kmax
      write(10,3004) (((x(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      write(10,3004) (((y(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      write(10,3004) (((z(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      write(10,3004) (((u(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      write(10,3004) (((v(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      write(10,3004) (((w(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      write(10,3004) (((p(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      write(10,3004) (((h(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      write(10,3004) (((qp(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      close(10)
c     box enclosing all no-slip boxes
      iws=imax
      iwp=1
      jws=jmax
      jwp=1
      kws=kmax
      kwp=1
      do l=1,lmax
       if (numbd(l,1).eq.0) then
        iws=min(iws,numbd(l,2))
        iwp=max(iwp,numbd(l,3))
        jws=min(jws,numbd(l,4))
        jwp=max(jwp,numbd(l,5))
        kws=min(kws,numbd(l,6))
        kwp=max(kwp,numbd(l,7))
       endif
      enddo
c     report
      open(unit=11,file='cfdship_report.txt',status='unknown')
      write(11,*) '*--- CFDShip CLASSICAL Report ---*'
      write(11,*) 'Reynolds number                    =',1./vis
      write(11,*) 'Froude number                      =',1./sqrt(fdnsi)
      write(11,*) 'Coef of friction                   =',cf
      write(11,*) 'Coef of pressure                   =',cp
      write(11,*) 'Coef of total                      =',cp+cf
      write(11,*) 'ShipArea                           =',area
      write(11,*) 'Steps computed                     =',nstep
      write(11,*) 'Cf0 ITTC-1957  0.075/(logRn-2)^2   =',cf0itt
      write(11,*) 'Cf0 Schoenherr                     =',cf0sch
      write(11,*) '  (hydrostatic/water-line part)    =',cpwl
      if (nlid.gt.0) write(11,*) '  (lid part in Cp)                 =',
     1      cplid
      write(11,*) 'final res_mom (rms du/dt)          =',resmom
      write(11,*) 'final div rms                      =',divrms
      write(11,*) 'imax                               =',imax
      write(11,*) 'jmax                               =',jmax
      write(11,*) 'kmax                               =',kmax
      write(11,*) 'dt                                 =',dt
      close(11)
c     hull surface (both sides) and free surface (both sides), bottom
      open(unit=12,file='cfdship_surface.tec',status='unknown')
      write(12,3001) 'cfdship_surface.tec'
      write(12,3002)
      call wzone(12,1,iws,iwp,jws+1,jwp+1,kws,kwp,1.0d0,0)
      call wzone(12,2,iws,iwp,jws+1,jwp+1,kws,kwp,-1.0d0,0)
      call wzone(12,3,1,imax,1,jmax,1,1,1.0d0,1)
      call wzone(12,4,1,imax,1,jmax,1,1,-1.0d0,1)
      call wzone(12,5,1,imax,1,jmax,kmax,kmax,1.0d0,0)
      close(12)
c     wave profile on the hull (x from midship)
      open(unit=13,file='cfdship_wave_profile.tec',status='unknown')
      write(13,3001) 'cfdship_wave_profile.tec'
      write(13,'(a)') 'VARIABLES = L,H'
      write(13,'(a,i5,a)') ' ZONE i=',imax,', F=Block'
      xmid=0.5d0*(x(iws,1,1)+x(iwp,1,1))
      write(13,3004) (x(imax+1-i,1,1)-xmid,i=1,imax)
      write(13,3004) (h(imax+1-i,1,1),i=1,imax)
      close(13)
c
      print *,'Cf=',cf,' Cp=',cp,' Ct=',cf+cp
      print *,'FINISH'
      return
      end
c
c-----------------------------------------------------------------------
c  wzone : one Tecplot zone; sy = sign of y (mirror), mz = 1: z = -h
c-----------------------------------------------------------------------
      subroutine wzone(iu,iz,is,ip,js,jp,ks,kp,sgy,mz)
      include 'cfdship.inc'
 3004 format(6e16.8)
 3005 format('ZONE T="Zone ',i2,'", I=',i5,',J=',i5,',K=',i5,',F=Block')
      write(iu,3005) iz,ip-is+1,jp-js+1,kp-ks+1
      write(iu,3004) (((x(i,j,k),i=is,ip),j=js,jp),k=ks,kp)
      write(iu,3004) (((sgy*y(i,j,k),i=is,ip),j=js,jp),k=ks,kp)
      if (mz.eq.1) then
       write(iu,3004) (((-h(i,j,k),i=is,ip),j=js,jp),k=ks,kp)
      else
       write(iu,3004) (((z(i,j,k),i=is,ip),j=js,jp),k=ks,kp)
      endif
      write(iu,3004) (((u(i,j,k),i=is,ip),j=js,jp),k=ks,kp)
      write(iu,3004) (((v(i,j,k),i=is,ip),j=js,jp),k=ks,kp)
      write(iu,3004) (((w(i,j,k),i=is,ip),j=js,jp),k=ks,kp)
      write(iu,3004) (((p(i,j,k),i=is,ip),j=js,jp),k=ks,kp)
      write(iu,3004) (((h(i,j,k),i=is,ip),j=js,jp),k=ks,kp)
      write(iu,3004) (((ut(i,j,k),i=is,ip),j=js,jp),k=ks,kp)
      return
      end
c
c=======================================================================
c  divcheck : rms of div(u) and of du/dt (convergence history)
c=======================================================================
      subroutine divcheck
      include 'cfdship.inc'
      s=0.0d0
      r=0.0d0
      resmax=0.0d0
      do k=2,kmax-1
       do j=2,jmax-1
        do i=2,imax-1
         call divergence(i,j,k,div)
         s=s+div**2
         d2=(u(i,j,k)-u2(i,j,k))**2+(v(i,j,k)-v2(i,j,k))**2
     1     +(w(i,j,k)-w2(i,j,k))**2
         r=r+d2
         if (dsqrt(d2)*ddt.gt.resmax) resmax=dsqrt(d2)*ddt
        enddo
       enddo
      enddo
      npt=(imax-2)*(jmax-2)*(kmax-2)
      divrms=dsqrt(s/dble(npt))
      resmom=dsqrt(r/dble(npt))*ddt
      return
      end
c
      subroutine divergence(i,j,k,div)
      include 'cfdship.inc'
      ue=(u(i+1,j,k)-u(i-1,j,k))*0.5d0
      uh=(u(i,j+1,k)-u(i,j-1,k))*0.5d0
      us=(u(i,j,k+1)-u(i,j,k-1))*0.5d0
      ve=(v(i+1,j,k)-v(i-1,j,k))*0.5d0
      vh=(v(i,j+1,k)-v(i,j-1,k))*0.5d0
      vs=(v(i,j,k+1)-v(i,j,k-1))*0.5d0
      we=(w(i+1,j,k)-w(i-1,j,k))*0.5d0
      wh=(w(i,j+1,k)-w(i,j-1,k))*0.5d0
      ws=(w(i,j,k+1)-w(i,j,k-1))*0.5d0
      div=(ex(i,j,k)*ue+hx(i,j,k)*uh+sx(i,j,k)*us)
     1   +(ey(i,j,k)*ve+hy(i,j,k)*vh+sy(i,j,k)*vs)
     2   +(ez(i,j,k)*we+hz(i,j,k)*wh+sz(i,j,k)*ws)
      return
      end
c
c-----------------------------------------------------------------------
c  slope (van Leer) and the TVD correction of the upwind difference
c-----------------------------------------------------------------------
      double precision function slope(a,b)
      implicit real*8 (a-h,o-z)
      if (a*b.le.0.0d0) then
       slope=0.0d0
      else
       slope=2.0d0*a*b/(a+b)
      endif
      return
      end
c
      double precision function tvdc(fm2,fm1,f0,fp1,fp2,c)
      implicit real*8 (a-h,o-z)
      if (c.ge.0.0d0) then
       tvdc= 0.5d0*(slope(fp1-f0,f0-fm1)-slope(f0-fm1,fm1-fm2))
      else
       tvdc=-0.5d0*(slope(fp1-f0,fp2-fp1)-slope(f0-fm1,fp1-f0))
      endif
      return
      end
c
      logical function inref(i,j,k)
      implicit real*8 (a-h,o-z)
      common /pref/imin_p,imax_p,jmin_p,jmax_p,kmin_p,kmax_p
      inref=(i.ge.imin_p.and.i.le.imax_p.and.j.ge.jmin_p.and.
     1      j.le.jmax_p.and.k.ge.kmin_p.and.k.le.kmax_p)
      return
      end
c
c=======================================================================
c  qpbound : boundary values of the pressure unknown qp
c=======================================================================
      subroutine qpbound
      include 'cfdship.inc'
      do k=2,kmax-1
       do j=1,jmax
        qp(1,j,k)=qp(2,j,k)
        qp(imax,j,k)=qp(imax-1,j,k)
       enddo
       do i=1,imax
        qp(i,1,k)=qp(i,2,k)
        qp(i,jmax,k)=qp(i,jmax-1,k)
       enddo
      enddo
      do j=1,jmax
       do i=1,imax
        if (num_fs.ne.1) qp(i,j,1)=qp(i,j,2)
        if (nlid.gt.0) then
         if (klid(i,j).eq.2) qp(i,j,1)=qp(i,j,2)
        endif
        qp(i,j,kmax)=qp(i,j,kmax-1)
       enddo
      enddo
      do k=kmin_p,kmax_p
       if (k.eq.1.and.num_fs.eq.1) cycle
       do j=jmin_p,jmax_p
        do i=imin_p,imax_p
         qp(i,j,k)=0.0d0
        enddo
       enddo
      enddo
      return
      end
c
c=======================================================================
c  qpline : one sweep of line SOR along j (TDMA)
c=======================================================================
      subroutine qpline(lstep,resp)
      include 'cfdship.inc'
      dimension aa(jn),bb(jn),cc(jn),rr(jn),qn(jn)
      logical inref
c
      if (lstep.gt.0) then
       kstart=2
       klast=kmax-1
       istart=2
       ilast=imax-1
      else
       kstart=kmax-1
       klast=2
       istart=imax-1
       ilast=2
      endif
      do k=kstart,klast,lstep
       do i=istart,ilast,lstep
        do j=2,jmax-1
         qem=(qp(i+1,j,k)-qp(i-1,j,k))*0.5d0
         qsm=(qp(i,j,k+1)-qp(i,j,k-1))*0.5d0
         qep=(qp(i+1,j,k)+qp(i-1,j,k))*0.5d0
         qsp=(qp(i,j,k+1)+qp(i,j,k-1))*0.5d0
         qeh=(qp(i+1,j+1,k)-qp(i+1,j-1,k)
     1      -qp(i-1,j+1,k)+qp(i-1,j-1,k))*0.25d0
         qhs=(qp(i,j+1,k+1)-qp(i,j+1,k-1)
     1      -qp(i,j-1,k+1)+qp(i,j-1,k-1))*0.25d0
         qse=(qp(i+1,j,k+1)-qp(i+1,j,k-1)
     1      -qp(i-1,j,k+1)+qp(i-1,j,k-1))*0.25d0
         g2=gam2(i,j,k)
         aa(j)=alp2(i,j,k)-0.5d0*g2
         cc(j)=alp2(i,j,k)+0.5d0*g2
         bb(j)=-2.0d0*(alp1(i,j,k)+alp2(i,j,k)+alp3(i,j,k))
         rest=2.0d0*(alp1(i,j,k)*qep+alp3(i,j,k)*qsp
     1       +bet1(i,j,k)*qeh+bet2(i,j,k)*qhs+bet3(i,j,k)*qse)
     2       +(gam1(i,j,k))*qem
     3       +(gam3(i,j,k))*qsm
         rr(j)=dp(i,j,k)-rest
         res=aa(j)*qp(i,j-1,k)+bb(j)*qp(i,j,k)+cc(j)*qp(i,j+1,k)-rr(j)
         resp=resp+res**2
        enddo
c       j=1 and j=jmax: Dirichlet in the reference box, else Neumann
        if (inref(i,1,k)) then
         aa(2)=0.0d0
        else
         bb(2)=bb(2)+aa(2)
         aa(2)=0.0d0
        endif
        jm=jmax-1
        if (inref(i,jmax,k)) then
         cc(jm)=0.0d0
        else
         bb(jm)=bb(jm)+cc(jm)
         cc(jm)=0.0d0
        endif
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
      return
      end
c
c=======================================================================
c  restgrid : rest grid for the moving grid
c    kd    deepest k of the hull boxes (the grid moves for k <= kd)
c    nmono 1 for hull lines whose z0 is not increasing with k
c    gw    rest distance from the hull point (i,1,k)
c    jr    first j at the rest distance >= 0.005 from the hull
c    wsec  section weight of the motion (nmovg 10: 1 on the fore part,
c          0 on the aft part, smooth between 45 % and 55 % of the hull)
c=======================================================================
      subroutine restgrid
      include 'cfdship.inc'
c
      open(5,file='cfdship_gridin.xyz',status='old')
      read(5,*) izone,imx,jmx,kmx
      read(5,2004) (((x0(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      read(5,2004) (((y0(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
      read(5,2004) (((z0(i,j,k),i=1,imax),j=1,jmax),k=1,kmax)
 2004 format(6e16.8)
      close(5)
      kd=2
      do l=1,lmax
       if (numbd(l,1).eq.0.and.numbd(l,4).eq.1.and.numbd(l,5).eq.1)
     1   kd=max(kd,numbd(l,7))
      enddo
      do i=1,imax
       nmono(i)=0
       do k=1,kd-1
        if (z0(i,1,k+1).le.z0(i,1,k)) nmono(i)=1
       enddo
      enddo
      do k=1,kmax
       do j=1,jmax
        do i=1,imax
         gw(i,j,k)=dsqrt((x0(i,j,k)-x0(i,1,k))**2+(y0(i,j,k)-y0(i,1,k))**2
     1     +(z0(i,j,k)-z0(i,1,k))**2)
        enddo
       enddo
      enddo
      do i=1,imax
       jr(i)=jmax
       do j=jmax,1,-1
        d=dsqrt((x0(i,j,1)-x0(i,1,1))**2+(y0(i,j,1)-y0(i,1,1))**2
     1     +(z0(i,j,1)-z0(i,1,1))**2)
        if (d.ge.0.005d0) jr(i)=j
       enddo
      enddo
      do i=1,imax
       wsec(i)=1.0d0
      enddo
      if (nmovg.eq.10) then
       ib=0
       ie=0
       do i=1,imax
        d=0.0d0
        do k=1,kd
         if (y0(i,1,k).gt.1.0d-6) d=max(d,z0(i,1,k)-z0(i,1,1))
        enddo
        if (d.gt.0.0d0) then
         if (ib.eq.0) ib=i
         ie=i
        endif
       enddo
       if (ie.gt.ib) then
        do i=1,imax
         xs=(x0(i,1,1)-x0(ib,1,1))/(x0(ie,1,1)-x0(ib,1,1))
         s=min(1.0d0,max(0.0d0,(xs-0.45d0)/max(1.0d-6,0.55d0-0.45d0)))
         wsec(i)=1.0d0-s*s*(3.0d0-2.0d0*s)
        enddo
       endif
      endif
      return
      end
c
c=======================================================================
c  movegrid : the free-surface grid follows the wave z = -h
c    (1) vertical shift  z = z0 - hm*f, f = 1 at k=1, 0 at the keel kd
c    (2) the hull point slides along the rest hull line (wall-sided above
c        the rest water line); its horizontal displacement is applied to
c        the neighbouring points with a weight decreasing from the hull
c    hm = h(i,jr) * ramp factor * section weight
c=======================================================================
      subroutine movegrid
      include 'cfdship.inc'
      dimension dxw(kn),dyw(kn),dgk(kn)
c
      ramp=min(1.0d0,dble(n)/dble(nramp))
      smax=1.0d0
      do i=1,imax
       hm=h(i,jr(i),1)*ramp
       if (nmovg.eq.10) hm=hm*wsec(i)
       dep=z0(i,1,kd)-z0(i,1,1)
       m=1
       do k=1,kd
        f=(z0(i,1,kd)-z0(i,1,k))/dep
        zt=z0(i,1,k)-hm*f
        dxw(k)=0.0d0
        dyw(k)=0.0d0
        if (nmono(i).eq.0) then
         do while (m.lt.kd-1.and.zt.gt.z0(i,1,m+1))
          m=m+1
         enddo
         t=(zt-z0(i,1,m))/(z0(i,1,m+1)-z0(i,1,m))
         dxw(k)=x0(i,1,m)+t*(x0(i,1,m+1)-x0(i,1,m))-x0(i,1,k)
         dyw(k)=y0(i,1,m)+t*(y0(i,1,m+1)-y0(i,1,m))-y0(i,1,k)
         if (zt.lt.z0(i,1,1)) then
          dxw(k)=x0(i,1,1)-x0(i,1,k)
          dyw(k)=y0(i,1,1)-y0(i,1,k)
         endif
        endif
c       horizontal sliding at most the vertical shift
        dzk=smax*dabs(hm*f)
        dxw(k)=max(-dzk,min(dzk,dxw(k)))
        dyw(k)=max(-dzk,min(dzk,dyw(k)))
        dgk(k)=max(0.05d0,3.0d0*dsqrt(dxw(k)**2+dyw(k)**2))
       enddo
       do j=1,jmax
        hm=h(i,max(j,jr(i)),1)*ramp
        if (nmovg.eq.10) hm=hm*wsec(i)
        dep=z0(i,j,kd)-z0(i,j,1)
        do k=1,kd
         f=(z0(i,j,kd)-z0(i,j,k))/dep
         g=max(0.0d0,1.0d0-gw(i,j,k)/dgk(k))
         x(i,j,k)=x0(i,j,k)+g*dxw(k)
         y(i,j,k)=y0(i,j,k)+g*dyw(k)
         z(i,j,k)=z0(i,j,k)-hm*f
        enddo
       enddo
      enddo
      return
      end

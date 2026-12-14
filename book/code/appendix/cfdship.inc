c     CFDShip CLASSICAL : array sizes and common blocks
      parameter (in=100,jn=100,kn=100,ln=60,mn=7)
      implicit real*8 (a-h,o-z)
c     time step counter, steps, restart switch
      common /ita/n,nmax,numrst
c     velocity, pressure, previous velocity, pressure unknown
      common /var/u(in,jn,kn),v(in,jn,kn),w(in,jn,kn),p(in,jn,kn)
      common /var2/u2(in,jn,kn),v2(in,jn,kn),w2(in,jn,kn),qp(in,jn,kn)
c     grid (z downward) and wave height h (upward, k=1)
      common /grid/x(in,jn,kn),y(in,jn,kn),z(in,jn,kn),h(in,jn,kn)
      common /box1/imax,jmax,kmax,nup1d
      common /box2/dt,vis,pi,uconst,ddt
c     eddy viscosity
      common /rn/ut(in,jn,kn)
      common /step/mmax_v,mmax_p,mmax_c
      common /sor/acp,acu,act,acf,dp(in,jn,kn)
c     boundary boxes: type, i1,i2, j1,j2, k1,k2
      common /bnd/numbd(ln,mn),lmax
c     pressure reference box (p = 0)
      common /pref/imin_p,imax_p,jmin_p,jmax_p,kmin_p,kmax_p
c     metrics (ex = d(xi)/dx, hx = d(eta)/dx, sx = d(zeta)/dx, ...)
      common /met/ex(in,jn,kn),hx(in,jn,kn),sx(in,jn,kn)
     1          ,ey(in,jn,kn),hy(in,jn,kn),sy(in,jn,kn)
     2          ,ez(in,jn,kn),hz(in,jn,kn),sz(in,jn,kn)
     3          ,alp1(in,jn,kn),alp2(in,jn,kn),alp3(in,jn,kn)
     4          ,bet1(in,jn,kn),bet2(in,jn,kn),bet3(in,jn,kn)
     5          ,gam1(in,jn,kn),gam2(in,jn,kn),gam3(in,jn,kn)
c     metrics of the free surface (2-D)
      common /met3/hex(in,jn),hey(in,jn),hhx(in,jn),hhy(in,jn)
      common /turb1/num_turb,num_intg
c     free surface switch, h = 0 box, iterations, 1/Fn**2
      common /fs/num_fs,ihmin,ihmax,jhmin,jhmax,khmin,khmax,mmaxf,fdnsi
      common /fsd/cdamp,ndamp,ndampi
c     lid of the hull above the water line (klid 0: none, 1: free, 2: wetted)
      common /lid/hlid(in,jn),cplid,klid(in,jn),nlid
c     resistance coefficients
      common /resit/area,cp,cf,cf0itt,cf0sch,cpwl
      common /diag/resmom,resmax,respois,divrms,ndiag
      common /opt3/crc
c     moving grid: nmovg 0 fixed, 7 whole hull, 10 fore part only
      common /mov/nmovg,nramp
      common /rest/x0(in,jn,kn),y0(in,jn,kn),z0(in,jn,kn),gw(in,jn,kn)
      common /rest2/wsec(in),kd,jr(in),nmono(in)
      common /qinc/pinc(in,jn,kn)

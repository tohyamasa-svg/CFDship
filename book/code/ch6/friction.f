      do k=kws,kwp-1
        do i=iws,iwp-1
c
c -- Culc Area(Vector exterior product)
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
c
c -- Culc wall-distance (normal to the wall)
         disinv=2.0d0*area_d/dabs((x(i,2,k)-x(i,1,k))*vecEx
     1           +(y(i,2,k)-y(i,1,k))*vecEy+(z(i,2,k)-z(i,1,k))*vecEz)
c
c -- Culc contravariant vector(direction e)
         ucv=u(i,2,k)*ex(i,2,k)+v(i,2,k)*ey(i,2,k)+w(i,2,k)*ez(i,2,k)
c
c -- Culc contravariant vector(direction s)
         wcv=u(i,2,k)*sx(i,2,k)+v(i,2,k)*sy(i,2,k)+w(i,2,k)*sz(i,2,k)
c
c -- Culc Friction & Area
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
c
        enddo
      enddo
c
      area_inv=1.0d0/area
      cf=cfm*area_inv

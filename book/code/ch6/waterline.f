      do k=kws,kwp-1
        do i=iws,iwp-1
c
c -- Culc Area(Vector exterior product)
         if(num_fs.eq.1.and.k.eq.1.and.(nmovg.eq.0.or.nmovg.eq.9.or.
      1    nmovg.eq.10)) then
          vecAy=y(i+1,1,k)-y(i,1,k)
          vecAz=z(i+1,1,k)-z(i,1,k)
          vecBy=y(i,1,k+1)-y(i,1,k)
          vecBz=z(i,1,k+1)-z(i,1,k)
          area_yz=vecAy*vecBz-vecAz*vecBy
          vecAx=x(i+1,1,k)-x(i,1,k)
          vecBx=x(i,1,k+1)-x(i,1,k)
          area_zx=vecAz*vecBx-vecAx*vecBz
          dl=dsqrt(vecAx**2+vecAy**2)
          hh=0.5d0*(h(i,1,1)**2+h(i+1,1,1)**2)
          if (nmovg.eq.9.or.nmovg.eq.10)
      1     hh=0.5d0*(((1.0d0-wsec(i))*h(i,1,1))**2
      1                           +((1.0d0-wsec(i+1))*h(i+1,1,1))**2)
          pbyh=0.5d0*hh*fdnsi*dl/dsqrt(area_yz**2+area_zx**2)
          if (area_yz.le.0.0) then
            area_d2=-dabs(area_yz)
          else
            area_d2=dabs(area_yz)
          endif
c
c -- Culc pressure resistance
          cpm=cpm+(area_d2*pbyh)
          cpwm=cpwm+(area_d2*pbyh)
         endif
c
        enddo
       enddo

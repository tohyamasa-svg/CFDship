      if (nlid.gt.0) then
       do j=1,jmax
        do i=1,imax
         if (klid(i,j).ge.1) then
           iel=0
           if (nmovg.eq.0) iel=1
           if (nmovg.eq.10) then
            if (wsec(i).lt.1.0d-6) iel=1
           endif
           if (iel.eq.0) then
            klid(i,j)=1
           else
            krel=0
            if (klid(i,j).eq.2.and.mrlid.eq.0) then
             if (p(i,j,1)-hlid(i,j)*fdnsi.lt.0.0d0) then
              klid(i,j)=1
              krel=1
              h(i,j,1)=min(h(i,j,1),hlid(i,j))
             endif
            endif
            if (krel.eq.0.and.klid(i,j).eq.1.and.h(i,j,1).gt.hlid(i,j))
      1       klid(i,j)=2
            if (klid(i,j).eq.2) h(i,j,1)=hlid(i,j)
          endif
         endif
        enddo
       enddo
      endif

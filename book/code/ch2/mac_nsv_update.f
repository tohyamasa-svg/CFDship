            pe=(p(i+1,j)-p(i-1,j))*0.5d0
            pn=(p(i,j+1)-p(i,j-1))*0.5d0
            px=ya(i,j)*( yn(i,j)*pe-ye(i,j)*pn)
            py=ya(i,j)*(-xn(i,j)*pe+xe(i,j)*pn)
c------------------------
c Reynolds stress terms
c------------------------
            ue=(u(i+1,j)-u(i-1,j))*0.5d0
            un=(u(i,j+1)-u(i,j-1))*0.5d0
            ux=ya(i,j)*( yn(i,j)*ue-ye(i,j)*un)
            uy=ya(i,j)*(-xn(i,j)*ue+xe(i,j)*un)
            ve=(v(i+1,j)-v(i-1,j))*0.5d0
            vn=(v(i,j+1)-v(i,j-1))*0.5d0
            vx=ya(i,j)*( yn(i,j)*ve-ye(i,j)*vn)
            vy=ya(i,j)*(-xn(i,j)*ve+xe(i,j)*vn)
            ute=(ut(i+1,j)-ut(i-1,j))*0.5d0
            utn=(ut(i,j+1)-ut(i,j-1))*0.5d0
            utx=ya(i,j)*( yn(i,j)*ute-ye(i,j)*utn)
            uty=ya(i,j)*(-xn(i,j)*ute+xe(i,j)*utn)
            rex=utx*ux+uty*uy
            rey=utx*vx+uty*vy
c
            spu=((-s1u+s2u-px+rex)*dt+u2(i,j))/((c1u-c2)*dt+1.0d0)-u(i,j)
            spv=((-s1v+s2v-py+rey)*dt+v2(i,j))/((c1v-c2)*dt+1.0d0)-v(i,j)
            u(i,j)=u(i,j)+acu*spu
            v(i,j)=v(i,j)+acu*spv

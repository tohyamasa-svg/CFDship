      DO 10 K = 2,KM
      DO 10 J = 2,JM
        UXD = XX(J,K)*(U(J+1,K)-U(J-1,K))+YX(J,K)*(U(J,K+1)-U(J,K-1))
        UYD = XY(J,K)*(U(J+1,K)-U(J-1,K))+YY(J,K)*(U(J,K+1)-U(J,K-1))
        VXD = XX(J,K)*(V(J+1,K)-V(J-1,K))+YX(J,K)*(V(J,K+1)-V(J,K-1))
        VYD = XY(J,K)*(V(J+1,K)-V(J-1,K))+YY(J,K)*(V(J,K+1)-V(J,K-1))
        Q(J,K) = -.25*(UXD*UXD+2.*UYD*VXD+VYD*VYD)+.5*(UXD+VYD)*DTI
   10 CONTINUE

      ! The load of what every integrator's fast path carries of the bodies (see swiftest_fast_decl.inc). The spare lanes
      ! hold massless bodies at distinct places, so that every lane's arithmetic stays finite; the weights w keep them
      ! out of everything a real body sees, and the Kepler solve and the sums over the bodies stop at n.
         do j = 1, NL
            if (j <= n) then
               rx(j) = pl%rh(1, j); ry(j) = pl%rh(2, j); rz(j) = pl%rh(3, j)
               vx(j) = pl%vh(1, j); vy(j) = pl%vh(2, j); vz(j) = pl%vh(3, j)
               ax(j) = pl%ah(1, j); ay(j) = pl%ah(2, j); az(j) = pl%ah(3, j)
               gm(j) = pl%Gmass(j); mu(j) = pl%mu(j)
               isperi(j) = pl%isperi(j); peri(j) = pl%peri(j); atp(j) = pl%atp(j)
               w(j) = 1.0_DP
            else
               rx(j) = real(j, DP); ry(j) = 0.0_DP; rz(j) = 0.0_DP
               vx(j) = 0.0_DP; vy(j) = 0.0_DP; vz(j) = 0.0_DP
               ax(j) = 0.0_DP; ay(j) = 0.0_DP; az(j) = 0.0_DP
               gm(j) = 0.0_DP; mu(j) = 1.0_DP
               isperi(j) = 0; peri(j) = 0.0_DP; atp(j) = 0.0_DP
               w(j) = 0.0_DP
            end if
         end do
         rbx(:) = rx(:); rby(:) = ry(:); rbz(:) = rz(:)

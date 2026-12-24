      subroutine kepler_drift_nl(mu_in, rx_in, ry_in, rz_in, vx_in, vy_in, vz_in, dt_s, cdt_v, lvar_dt, lok_all)
         !! Inline fixed-lane NL Kepler drift (adapted from REBOUND WHFast512, Javaheri, Rein & Tamayo 2023;
         !! Dagli & Rein 2026) with explicit unrolled Stumpff Horner passes for the 2/4/8/16-body fast paths.
         implicit none
         real(DP), dimension(NL), intent(in)    :: mu_in, cdt_v
         real(DP), dimension(NL), intent(inout) :: rx_in, ry_in, rz_in, vx_in, vy_in, vz_in
         real(DP),                intent(in)    :: dt_s
         logical,                 intent(in)    :: lvar_dt
         logical,                 intent(out)   :: lok_all
         real(DP), parameter :: ZMAX = 2.5_DP
         real(DP), parameter :: DXTOL = 1.0e-8_DP
         real(DP), parameter :: IF2  = 1.0_DP / 2.0_DP
         real(DP), parameter :: IF3  = 1.0_DP / 6.0_DP
         real(DP), parameter :: IF4  = 1.0_DP / 24.0_DP
         real(DP), parameter :: IF5  = 1.0_DP / 120.0_DP
         real(DP), parameter :: IF6  = 1.0_DP / 720.0_DP
         real(DP), parameter :: IF7  = 1.0_DP / 5040.0_DP
         real(DP), parameter :: IF8  = 1.0_DP / 40320.0_DP
         real(DP), parameter :: IF9  = 1.0_DP / 362880.0_DP
         real(DP), parameter :: IF10 = 1.0_DP / 3628800.0_DP
         real(DP), parameter :: IF11 = 1.0_DP / 39916800.0_DP
         real(DP), parameter :: IF12 = 1.0_DP / 479001600.0_DP
         real(DP), parameter :: IF13 = 1.0_DP / 6227020800.0_DP
         real(DP), parameter :: IF14 = 1.0_DP / 87178291200.0_DP
         real(DP), parameter :: IF15 = 1.0_DP / 1307674368000.0_DP
         real(DP), parameter :: IF16 = 1.0_DP / 20922789888000.0_DP
         real(DP), parameter :: IF17 = 1.0_DP / 355687428096000.0_DP
         real(DP), parameter :: IF18 = 1.0_DP / 6402373705728000.0_DP
         real(DP), parameter :: IF19 = 1.0_DP / 121645100408832000.0_DP
         real(DP), parameter :: IF20 = 1.0_DP / 2432902008176640000.0_DP
         real(DP), parameter :: IF21 = 1.0_DP / 51090942171709440000.0_DP
         real(DP), dimension(NL) :: lmu, ldt, x0, y0, z0, u0, w0, s0
         real(DP), dimension(NL) :: r0, r0i, beta, eta0, zeta0, xx, dx, g0, g1, g2, g3, f, fp, fpp, ri
         real(DP), dimension(NL) :: z, x2, c2, c3
         logical,  dimension(NL) :: lok
         integer(I4B) :: j, ifl

         lmu(:) = mu_in(:)
         if (lvar_dt) then
            ldt(:) = cdt_v(:)
         else
            ldt(:) = dt_s
         end if
         x0(:) = rx_in(:); y0(:) = ry_in(:); z0(:) = rz_in(:)
         u0(:) = vx_in(:); w0(:) = vy_in(:); s0(:) = vz_in(:)
         if (n < NL) then
            lmu(n+1:NL) = lmu(1); ldt(n+1:NL) = ldt(1)
            x0(n+1:NL)  = x0(1);  y0(n+1:NL)  = y0(1);  z0(n+1:NL)  = z0(1)
            u0(n+1:NL)  = u0(1);  w0(n+1:NL)  = w0(1);  s0(n+1:NL)  = s0(1)
         end if

         do j = 1, NL
            r0(j) = sqrt(x0(j) * x0(j) + y0(j) * y0(j) + z0(j) * z0(j))
            r0i(j) = 1.0_DP / r0(j)
            beta(j) = 2.0_DP * lmu(j) * r0i(j) - (u0(j) * u0(j) + w0(j) * w0(j) + s0(j) * s0(j))
            eta0(j) = x0(j) * u0(j) + y0(j) * w0(j) + z0(j) * s0(j)
            zeta0(j) = lmu(j) - beta(j) * r0(j)
            xx(j) = ldt(j) * r0i(j) * (1.0_DP - ldt(j) * r0i(j) * eta0(j) * 0.5_DP * r0i(j))
         end do

         ! Halley pass 1 (degree 9)
         do j = 1, NL
            x2(j) = xx(j) * xx(j)
            z(j) = beta(j) * x2(j)
            c3(j) = IF3 - z(j) * (IF5 - z(j) * (IF7 - z(j) * IF9))
            c2(j) = IF2 - z(j) * (IF4 - z(j) * (IF6 - z(j) * IF8))
            g0(j) = 1.0_DP - z(j) * c2(j)
            g1(j) = (1.0_DP - z(j) * c3(j)) * xx(j)
            g2(j) = c2(j) * x2(j)
            g3(j) = c3(j) * x2(j) * xx(j)
            f(j) = r0(j) * xx(j) + eta0(j) * g2(j) + zeta0(j) * g3(j) - ldt(j)
            fp(j) = r0(j) + eta0(j) * g1(j) + zeta0(j) * g2(j)
            fpp(j) = eta0(j) * g0(j) + zeta0(j) * g1(j)
            xx(j) = xx(j) - 2.0_DP * f(j) * fp(j) / (2.0_DP * fp(j) * fp(j) - f(j) * fpp(j))
         end do

         ! Halley pass 2 (degree 11)
         do j = 1, NL
            x2(j) = xx(j) * xx(j)
            z(j) = beta(j) * x2(j)
            c3(j) = IF3 - z(j) * (IF5 - z(j) * (IF7 - z(j) * (IF9 - z(j) * IF11)))
            c2(j) = IF2 - z(j) * (IF4 - z(j) * (IF6 - z(j) * (IF8 - z(j) * IF10)))
            g0(j) = 1.0_DP - z(j) * c2(j)
            g1(j) = (1.0_DP - z(j) * c3(j)) * xx(j)
            g2(j) = c2(j) * x2(j)
            g3(j) = c3(j) * x2(j) * xx(j)
            f(j) = r0(j) * xx(j) + eta0(j) * g2(j) + zeta0(j) * g3(j) - ldt(j)
            fp(j) = r0(j) + eta0(j) * g1(j) + zeta0(j) * g2(j)
            fpp(j) = eta0(j) * g0(j) + zeta0(j) * g1(j)
            xx(j) = xx(j) - 2.0_DP * f(j) * fp(j) / (2.0_DP * fp(j) * fp(j) - f(j) * fpp(j))
         end do

         ! Newton pass (degree 21)
         do j = 1, NL
            x2(j) = xx(j) * xx(j)
            z(j) = beta(j) * x2(j)
            c3(j) = IF3 - z(j) * (IF5 - z(j) * (IF7 - z(j) * (IF9 - z(j) * (IF11 - z(j) * &
                    (IF13 - z(j) * (IF15 - z(j) * (IF17 - z(j) * (IF19 - z(j) * IF21))))))))
            c2(j) = IF2 - z(j) * (IF4 - z(j) * (IF6 - z(j) * (IF8 - z(j) * (IF10 - z(j) * &
                    (IF12 - z(j) * (IF14 - z(j) * (IF16 - z(j) * (IF18 - z(j) * IF20))))))))
            g1(j) = (1.0_DP - z(j) * c3(j)) * xx(j)
            g2(j) = c2(j) * x2(j)
            g3(j) = c3(j) * x2(j) * xx(j)
            f(j) = r0(j) * xx(j) + eta0(j) * g2(j) + zeta0(j) * g3(j) - ldt(j)
            fp(j) = r0(j) + eta0(j) * g1(j) + zeta0(j) * g2(j)
            dx(j) = f(j) / fp(j)
            xx(j) = xx(j) - dx(j)
         end do

         ! Final evaluation (degree 21)
         do j = 1, NL
            x2(j) = xx(j) * xx(j)
            z(j) = beta(j) * x2(j)
            c3(j) = IF3 - z(j) * (IF5 - z(j) * (IF7 - z(j) * (IF9 - z(j) * (IF11 - z(j) * &
                    (IF13 - z(j) * (IF15 - z(j) * (IF17 - z(j) * (IF19 - z(j) * IF21))))))))
            c2(j) = IF2 - z(j) * (IF4 - z(j) * (IF6 - z(j) * (IF8 - z(j) * (IF10 - z(j) * &
                    (IF12 - z(j) * (IF14 - z(j) * (IF16 - z(j) * (IF18 - z(j) * IF20))))))))
            g1(j) = (1.0_DP - z(j) * c3(j)) * xx(j)
            g2(j) = c2(j) * x2(j)
            g3(j) = c3(j) * x2(j) * xx(j)
            ri(j) = 1.0_DP / (r0(j) + eta0(j) * g1(j) + zeta0(j) * g2(j))
            f(j) = -lmu(j) * g2(j) * r0i(j)
            fp(j) = ldt(j) - lmu(j) * g3(j)
            fpp(j) = -lmu(j) * g1(j) * r0i(j) * ri(j)
            g0(j) = -lmu(j) * g2(j) * ri(j)
         end do

         do j = 1, NL
            lok(j) = (abs(dx(j)) <= DXTOL * abs(xx(j))) .and. (abs(z(j)) <= ZMAX) .and. (abs(ri(j)) <= huge(1.0_DP))
         end do

         if (all(lok(1:n))) then
            do j = 1, n
               rx_in(j) = x0(j) + (f(j) * x0(j) + fp(j) * u0(j))
               ry_in(j) = y0(j) + (f(j) * y0(j) + fp(j) * w0(j))
               rz_in(j) = z0(j) + (f(j) * z0(j) + fp(j) * s0(j))
               vx_in(j) = u0(j) + (fpp(j) * x0(j) + g0(j) * u0(j))
               vy_in(j) = w0(j) + (fpp(j) * y0(j) + g0(j) * w0(j))
               vz_in(j) = s0(j) + (fpp(j) * z0(j) + g0(j) * s0(j))
            end do
            iflag(1:n) = 0
            lok_all = .true.
         else
            lok_all = .true.
            do j = 1, n
               if (lok(j)) then
                  rx_in(j) = x0(j) + (f(j) * x0(j) + fp(j) * u0(j))
                  ry_in(j) = y0(j) + (f(j) * y0(j) + fp(j) * w0(j))
                  rz_in(j) = z0(j) + (f(j) * z0(j) + fp(j) * s0(j))
                  vx_in(j) = u0(j) + (fpp(j) * x0(j) + g0(j) * u0(j))
                  vy_in(j) = w0(j) + (fpp(j) * y0(j) + g0(j) * w0(j))
                  vz_in(j) = s0(j) + (fpp(j) * z0(j) + g0(j) * s0(j))
                  iflag(j) = 0
               else
                  call swiftest_drift_one(mu_in(j), rx_in(j), ry_in(j), rz_in(j), vx_in(j), vy_in(j), vz_in(j), ldt(j), ifl)
                  iflag(j) = ifl
                  if (ifl /= 0) lok_all = .false.
               end if
            end do
         end if
      end subroutine kepler_drift_nl

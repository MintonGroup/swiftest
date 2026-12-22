! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.
!
! Adapted from the vectorized Kepler solver of WHFast512 in REBOUND (https://github.com/hannorein/rebound, GPL-3.0;
! Javaheri, Rein & Tamayo 2023, arXiv:2307.05683; Dagli & Rein 2026, AJ 172, 319). We thank the REBOUND project.
!
! Body of the group solver of swiftest_drift_kepler_vec (swiftest_drift.f90), included in one internal subroutine
! per lane count. The including routine declares the lane count as the named constant NL and has dummy arguments
! i0 (first body of the group) and m (number of real bodies in it); everything else comes from the host. Every loop
! but the last runs over all NL lanes with no branches, so it compiles to straight vector code.
integer(I4B), intent(in) :: i0, m
real(DP), dimension(NL) :: lmu, ldt, x0, y0, z0, u0, w0, s0
real(DP), dimension(NL) :: r0, r0i, beta, eta0, zeta0, xx, dx, g0, g1, g2, g3, f, fp, fpp, ri
real(DP), dimension(NL) :: z, x2, c2, c3
logical, dimension(NL) :: lok
integer(I4B) :: j, it, np, ntop

lmu(1:m) = mu(i0:i0+m-1); ldt(1:m) = dt(i0:i0+m-1)
x0(1:m) = rx(i0:i0+m-1); y0(1:m) = ry(i0:i0+m-1); z0(1:m) = rz(i0:i0+m-1)
u0(1:m) = vx(i0:i0+m-1); w0(1:m) = vy(i0:i0+m-1); s0(1:m) = vz(i0:i0+m-1)
if (m < NL) then ! spare lanes repeat the group's first body
   lmu(m+1:NL) = lmu(1); ldt(m+1:NL) = ldt(1)
   x0(m+1:NL) = x0(1); y0(m+1:NL) = y0(1); z0(m+1:NL) = z0(1)
   u0(m+1:NL) = u0(1); w0(m+1:NL) = w0(1); s0(m+1:NL) = s0(1)
end if

do j = 1, NL
   r0(j) = sqrt(x0(j)**2 + y0(j)**2 + z0(j)**2)
   r0i(j) = 1.0_DP / r0(j)
   beta(j) = 2.0_DP * lmu(j) * r0i(j) - (u0(j)**2 + w0(j)**2 + s0(j)**2)
   eta0(j) = x0(j) * u0(j) + y0(j) * w0(j) + z0(j) * s0(j)
   zeta0(j) = lmu(j) - beta(j) * r0(j)
   ! WHFast's second-order guess
   xx(j) = ldt(j) * r0i(j) * (1.0_DP - ldt(j) * r0i(j) * eta0(j) * 0.5_DP * r0i(j))
end do

! Passes 1..NHALLEY are Halley steps, the next a Newton step (its correction measures how well the Halley steps
! converged), and the last evaluates f and g. Each starts from the Stiefel functions G0..G3 at the current X: Stumpff
! series to 1/21! (exact to double precision for |beta X**2| <= ZMAX) in Horner form, of fixed length so that each
! lane's result depends only on its own body.
do it = 1, NHALLEY + 2
   ! The Halley steps only bring X close, so they take shorter series (to 1/9! and 1/11!, as WHFast512 does); the
   ! Newton step and the final evaluation take the full one, which sets the result
   ntop = 21
   if (it == 1) ntop = 9
   if (it == 2) ntop = 11
   do j = 1, NL
      x2(j) = xx(j) * xx(j)
      z(j) = beta(j) * x2(j)
      c3(j) = INVFACT(ntop)
      c2(j) = INVFACT(ntop - 1)
   end do
   do np = ntop - 2, 3, -2
      do j = 1, NL
         c3(j) = INVFACT(np) - z(j) * c3(j)
         c2(j) = INVFACT(np - 1) - z(j) * c2(j)
      end do
   end do
   do j = 1, NL
      g0(j) = 1.0_DP - z(j) * c2(j)
      g1(j) = (1.0_DP - z(j) * c3(j)) * xx(j)
      g2(j) = c2(j) * x2(j)
      g3(j) = c3(j) * x2(j) * xx(j)
   end do

   if (it <= NHALLEY) then
      do j = 1, NL
         f(j) = r0(j) * xx(j) + eta0(j) * g2(j) + zeta0(j) * g3(j) - ldt(j)
         fp(j) = r0(j) + eta0(j) * g1(j) + zeta0(j) * g2(j)
         fpp(j) = eta0(j) * g0(j) + zeta0(j) * g1(j)
         xx(j) = xx(j) - 2.0_DP * f(j) * fp(j) / (2.0_DP * fp(j) * fp(j) - f(j) * fpp(j))
      end do
   else if (it == NHALLEY + 1) then
      do j = 1, NL
         f(j) = r0(j) * xx(j) + eta0(j) * g2(j) + zeta0(j) * g3(j) - ldt(j)
         fp(j) = r0(j) + eta0(j) * g1(j) + zeta0(j) * g2(j)
         dx(j) = f(j) / fp(j)
         xx(j) = xx(j) - dx(j)
      end do
   else
      do j = 1, NL
         ri(j) = 1.0_DP / (r0(j) + eta0(j) * g1(j) + zeta0(j) * g2(j))
         f(j) = -lmu(j) * g2(j) * r0i(j)            ! f - 1
         fp(j) = ldt(j) - lmu(j) * g3(j)            ! g
         fpp(j) = -lmu(j) * g1(j) * r0i(j) * ri(j)  ! fdot
         g0(j) = -lmu(j) * g2(j) * ri(j)            ! gdot - 1
      end do
   end if
end do

! The comparisons are false for NaN, so a lane that went non-finite is not ok
do j = 1, m
   lok(j) = (abs(dx(j)) <= DXTOL * abs(xx(j))) .and. (abs(beta(j) * xx(j) * xx(j)) <= ZMAX) &
            .and. (abs(ri(j)) <= huge(1.0_DP))
end do
do j = 1, m
   if (lok(j)) then
      rx(i0+j-1) = x0(j) + (f(j) * x0(j) + fp(j) * u0(j))
      ry(i0+j-1) = y0(j) + (f(j) * y0(j) + fp(j) * w0(j))
      rz(i0+j-1) = z0(j) + (f(j) * z0(j) + fp(j) * s0(j))
      vx(i0+j-1) = u0(j) + (fpp(j) * x0(j) + g0(j) * u0(j))
      vy(i0+j-1) = w0(j) + (fpp(j) * y0(j) + g0(j) * w0(j))
      vz(i0+j-1) = s0(j) + (fpp(j) * z0(j) + g0(j) * s0(j))
      iflag(i0+j-1) = 0
   else
      ! Scalar fallback for the lanes the fixed iteration did not settle
      call swiftest_drift_one(mu(i0+j-1), rx(i0+j-1), ry(i0+j-1), rz(i0+j-1), vx(i0+j-1), vy(i0+j-1), vz(i0+j-1), &
                              dt(i0+j-1), iflag(i0+j-1))
   end if
end do

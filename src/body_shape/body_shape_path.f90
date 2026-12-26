! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (body_shape) s_body_shape_path
   !! author: David A. Minton
   !!
   !! The queries every shape answers the same way, through its distance, bounds and segment test
   implicit none

contains

   module function body_shape_path_hit(self, path, radius, dev, t, tol, nchord) result(lhit)
      !! author: David A. Minton
      !!
      !! Swept test along a curved path. A path p(t) (path%at(t)) with $|p''| \le 8\,\mathrm{dev}$ strays at most
      !! $d = \mathrm{dev}\,(t_b - t_a)^2$ from its chord over a piece $[t_a, t_b]$ of the step (the error of linear
      !! interpolation, which holds for vectors as it does for each component), so the path's swept sphere lies within the
      !! chord's sphere grown by d. Each piece is ruled out by its ends' distance bounds if they can; then, once d is below
      !! the tolerance, the chord gets the exact test; before that, the grown sphere does, along the chord: if it misses,
      !! so does the path, and if it first touches at s, the path cannot touch before s either, so the piece starts again
      !! from there (conservative advancement in time). The piece is then halved, which divides its d by 4: advancing
      !! alone can creep along a path that skims the surface. The pieces are taken in time order, left half first, so the
      !! first contact found is the earliest.
      !!
      !! For dev, with $\Delta t$ the step: an orbit with acceleration a, seen from a body that does not spin, strays by at
      !! most $\max |a| \Delta t^2 / 8$. Seen from a body spinning at $\omega$, $y = R(t) x$ gives
      !! $|y''| \le |a| + 2 \omega |v| + \omega^2 r$, with v the inertial velocity relative to the body and r the
      !! distance from its centre, so $\mathrm{dev} = (\max |a| + 2 \omega \max |v| + \omega^2 \max r) \Delta t^2 / 8$.
      implicit none
      ! Arguments
      class(body_shape_geometry), intent(in)            :: self
      class(body_shape_path),     intent(in)            :: path
      real(DP),                   intent(in)            :: radius
      real(DP),                   intent(in)            :: dev
      real(DP),                   intent(out)           :: t
      real(DP),                   intent(in),  optional :: tol
      integer(I4B),               intent(out), optional :: nchord
      logical                                           :: lhit
      ! Internals
      integer(I4B), parameter :: MAX_DEPTH = 40     !! Most halvings of the step
      integer(I4B), parameter :: MAX_CHORDS = 1000  !! Most chords tested with a grown sphere
      real(DP),     dimension(NDIM, 0:MAX_DEPTH + 1) :: pstack !! Right ends of the pieces still to be done
      real(DP),     dimension(0:MAX_DEPTH + 1)       :: tstack !! Their fractions of the step
      real(DP),     dimension(0:MAX_DEPTH + 1)       :: sstack !! Lower bounds on their distances
      integer(I4B), dimension(0:MAX_DEPTH + 1)       :: dstack !! Their depths
      real(DP),     dimension(NDIM) :: pa, pb, pm
      real(DP)                      :: ta, tb, tm, sa, sb, sm, shi, d, f, ts, tolerance
      integer(I4B)                  :: n, depth, nc

      t = 1.0_DP
      lhit = .false.
      nc = 0
      if (present(tol)) then
         tolerance = tol
      else if (radius > 0.0_DP) then
         tolerance = 1.0e-3_DP * radius
      else
         tolerance = 1.0e-9_DP * self%r_out
      end if

      ta = 0.0_DP
      pa(:) = path%at(0.0_DP)
      call self%bounds(pa, sa, shi)
      ! The stack holds the right end of each piece; the left end is the right end of the piece done before it
      n = 0
      tstack(0) = 1.0_DP
      pstack(:, 0) = path%at(1.0_DP)
      call self%bounds(pstack(:, 0), sstack(0), shi)
      dstack(0) = 0
      do while (n >= 0)
         tb = tstack(n)
         pb(:) = pstack(:, n)
         sb = sstack(n)
         depth = dstack(n)
         f = tb - ta
         d = max(dev, 0.0_DP) * f**2
         if ((min(sa, sb) <= radius + d) .or. (0.5_DP * (sa + sb - norm2(pb - pa)) <= radius + d)) then
            if ((d <= tolerance) .or. (depth >= MAX_DEPTH) .or. (nc >= MAX_CHORDS)) then
               ! The path is within the tolerance of this chord (or the work is capped)
               nc = nc + 1
               if (self%segment_hit(pa, pb, radius, ts)) then
                  t = ta + ts * f
                  lhit = .true.
                  exit
               end if
            else
               nc = nc + 1
               if (self%segment_hit(pa, pb, radius, ts, dev=d)) then
                  if ((ts > 0.0_DP) .and. (ts < 1.0_DP)) then
                     ! No contact before ts: start the piece from there
                     ta = ta + ts * f
                     pa(:) = path%at(ta)
                     call self%bounds(pa, sa, shi)
                  end if
                  ! and halve it: push its middle, whose piece is done first
                  tm = 0.5_DP * (ta + tb)
                  pm(:) = path%at(tm)
                  call self%bounds(pm, sm, shi)
                  n = n + 1
                  tstack(n) = tm
                  pstack(:, n) = pm(:)
                  sstack(n) = sm
                  dstack(n - 1) = depth + 1
                  dstack(n) = depth + 1
                  cycle
               end if
            end if
         end if
         ! On to the next piece, which starts where this one ends
         ta = tb
         pa(:) = pb(:)
         sa = sb
         n = n - 1
      end do
      if (present(nchord)) nchord = nc

      return
   end function body_shape_path_hit


   module function body_shape_inside(self, x) result(linside)
      !! author: David A. Minton
      !!
      !! Inside test: the bounds decide all but the points near the surface, which take the exact distance
      implicit none
      ! Arguments
      class(body_shape_geometry), intent(in) :: self
      real(DP), dimension(NDIM),  intent(in) :: x
      logical                                :: linside
      ! Internals
      real(DP) :: slo, shi

      call self%bounds(x, slo, shi)
      if (slo > 0.0_DP) then
         linside = .false.
      else if (shi < 0.0_DP) then
         linside = .true.
      else
         linside = (self%distance(x) < 0.0_DP)
      end if

      return
   end function body_shape_inside

end submodule s_body_shape_path

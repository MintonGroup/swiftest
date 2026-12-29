! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (body_shape) s_body_shape_exchange
   !! author: David A. Minton
   !!
   !! Radiative exchange between the faces of a triangle mesh: view factors and the recoil of the light that escapes.
   !!
   !! Every face emits nray rays from points spread evenly over it, with directions spread as the cosine law of a diffuse
   !! emitter. The four coordinates of the rays, two for the point and two for the direction, follow an additive
   !! recurrence on the generalized golden ratio (a rank-1 low-discrepancy sequence) that runs on from face to face, so
   !! the result is reproducible and does not depend on the number of threads.
   !!
   !! A ray from face i that lands on face j also samples the reversed path from j to i. The two faces' samples of a pair
   !! are combined with the balance heuristic (Veach and Guibas 1995, SIGGRAPH 95, 419), which gives each ray between them
   !! the weight $A_i A_j / [(A_i + A_j) n_\mathrm{ray}]$ in $A_i F_{ij}$ and $A_j F_{ji}$ alike. Reciprocity then holds by
   !! construction, and a small face is not swamped by a single ray from a large one.
   !!
   !! Light absorbed by the body that emitted it leaves no net momentum: the impulse on the two faces is equal and opposite
   !! and acts along the ray, which passes through both, so that the torques cancel too (Rozitis and Green 2013, MNRAS
   !! 433, 603, Eq. 11). The recoil of a face is therefore that of a diffuse emitter with an open sky,
   !! $-\frac{2}{3} \hat{n}$, plus the mean direction of the light the body catches. Each caught ray is entered once in each
   !! sense, so a body that radiates uniformly feels no force or torque, to rounding.
   implicit none

   integer(I4B), parameter :: BLOCK_SIZE = 8192
      !! Faces traced between two extensions of the list of caught rays
   integer(I4B), parameter :: PARALLEL_MIN = 4096
      !! Fewest faces worth a team of threads for a product with F
   integer(I4B), parameter :: MAX_BOUNCE = 1000
      !! Most iterations of the solution for all the bounces
   real(DP),     parameter :: TOL_BOUNCE = 1.0e-13_DP
      !! Convergence of that solution, relative to its largest value
   real(DP), dimension(4), parameter :: GOLDEN = [0.8566748838545029_DP, 0.7338918566271260_DP, &
                                                  0.6287067210378087_DP, 0.5385972572236101_DP]
      !! Steps of the recurrence: powers -1 to -4 of the positive root of $x^5 = x + 1$

contains

   module subroutine body_shape_exchange_setup(self, mesh, nray)
      !! author: David A. Minton
      !!
      !! Only the rays that land on the body are kept, as their number on the face they leave and the face they meet. Their
      !! geometry is worked out again from the number when they are entered. A ray that meets the inside of a face started
      !! under a fold of the mesh, and counts as one that escapes.
      implicit none
      ! Arguments
      class(body_shape_exchange), intent(inout) :: self
      type(body_shape_mesh),      intent(in)    :: mesh
      integer(I4B),               intent(in)    :: nray
      ! Internals
      integer(I4B) :: nf, i, j, r, f0, f1
      integer(I8B) :: k, n, ncaught, p, q, row
      integer(I4B), dimension(:,:), allocatable :: hits
      integer(I4B), dimension(:),   allocatable :: ray, face, col
      integer(I8B), dimension(:),   allocatable :: start, fill, last
      real(DP),     dimension(:),   allocatable :: view, total
      real(DP),     dimension(NDIM) :: x, d, a, b
      real(DP),     dimension(6)    :: mom
      real(DP)                      :: w, dist

      nf = mesh%nface
      self%nface = nf
      self%nray = nray
      if (allocated(self%first)) deallocate(self%first, self%col, self%view, self%area, self%sky, self%recoil, &
                                            self%recoil_all, self%work)
      allocate(self%first(nf + 1), self%area(nf), self%sky(nf), self%recoil(6, nf), self%recoil_all(6, nf), self%work(nf))
      do i = 1, nf
         a(:) = mesh%tri(4:6, i) - mesh%tri(1:3, i)
         b(:) = mesh%tri(7:9, i) - mesh%tri(1:3, i)
         self%area(i) = 0.5_DP * norm2(cross(a, b))
      end do

      ! The rays that the body catches: start(i) is the first of face i
      allocate(hits(nray, BLOCK_SIZE), start(nf + 1), ray(nf), face(nf))
      ncaught = 0_I8B
      do f0 = 1, nf, BLOCK_SIZE
         f1 = min(nf, f0 + BLOCK_SIZE - 1)
         !$omp parallel do schedule(dynamic, 64) default(none) private(i, r, j, x, d, dist) &
         !$omp shared(f0, f1, nray, mesh, hits)
         do i = f0, f1
            do r = 1, nray
               call emit(mesh, nray, i, r, x, d)
               call mesh%first_hit(i, x, d, j, dist)
               if (j > 0) then
                  if (dot_product(d, mesh%pnorm(1:3, j)) >= 0.0_DP) j = 0
               end if
               hits(r, i - f0 + 1) = j
            end do
         end do
         !$omp end parallel do
         n = ncaught + count(hits(:, 1:f1 - f0 + 1) > 0, kind=I8B)
         call grow(ray, n)
         call grow(face, n)
         do i = f0, f1
            start(i) = ncaught + 1_I8B
            do r = 1, nray
               if (hits(r, i - f0 + 1) == 0) cycle
               ncaught = ncaught + 1_I8B
               ray(ncaught) = r
               face(ncaught) = hits(r, i - f0 + 1)
            end do
         end do
      end do
      start(nf + 1) = ncaught + 1_I8B
      deallocate(hits)

      ! The share of its light each face loses to the others. Sampling can take that of a face in a pit past all of it.
      allocate(total(nf))
      total(:) = 0.0_DP
      do i = 1, nf
         do k = start(i), start(i + 1) - 1_I8B
            j = face(k)
            w = weight(i, j)
            total(i) = total(i) + w / self%area(i)
            total(j) = total(j) + w / self%area(j)
         end do
      end do
      total(:) = max(total(:), 1.0_DP)

      ! Enter each caught ray in the rows of both its faces, and the momentum it gives back in both senses
      allocate(fill(nf + 1))
      fill(:) = 0_I8B
      do i = 1, nf
         fill(i) = fill(i) + start(i + 1) - start(i)
         do k = start(i), start(i + 1) - 1_I8B
            fill(face(k)) = fill(face(k)) + 1_I8B
         end do
      end do
      n = 1_I8B
      do i = 1, nf + 1
         self%first(i) = n
         if (i <= nf) n = n + fill(i)
      end do
      fill(:) = self%first(:)
      allocate(col(2_I8B * ncaught), view(2_I8B * ncaught))
      do i = 1, nf
         self%recoil(1:3, i) = -2.0_DP / 3.0_DP * mesh%pnorm(1:3, i)
         x(:) = (mesh%tri(1:3, i) + mesh%tri(4:6, i) + mesh%tri(7:9, i)) / 3.0_DP
         self%recoil(4:6, i) = cross(x, self%recoil(1:3, i))
      end do
      do i = 1, nf
         do k = start(i), start(i + 1) - 1_I8B
            j = face(k)
            w = weight(i, j) / max(total(i), total(j))
            col(fill(i)) = j
            view(fill(i)) = w / self%area(i)
            fill(i) = fill(i) + 1_I8B
            col(fill(j)) = i
            view(fill(j)) = w / self%area(j)
            fill(j) = fill(j) + 1_I8B
            call emit(mesh, nray, i, ray(k), x, d)
            mom(1:3) = w * d(:)
            mom(4:6) = w * cross(x, d)
            self%recoil(:, i) = self%recoil(:, i) + mom(:) / self%area(i)
            self%recoil(:, j) = self%recoil(:, j) - mom(:) / self%area(j)
         end do
      end do
      deallocate(ray, face, start, fill, total)

      ! Merge the rays between the same two faces
      allocate(last(nf))
      last(:) = 0_I8B
      p = 0_I8B
      q = 1_I8B
      do i = 1, nf
         row = p
         do k = q, self%first(i + 1) - 1_I8B
            j = col(k)
            if (last(j) > row) then
               view(last(j)) = view(last(j)) + view(k)
            else
               p = p + 1_I8B
               last(j) = p
               col(p) = j
               view(p) = view(k)
            end if
         end do
         q = self%first(i + 1)
         self%first(i) = row + 1_I8B
         self%sky(i) = max(0.0_DP, 1.0_DP - sum(view(row + 1_I8B:p)))
      end do
      self%first(nf + 1) = p + 1_I8B
      allocate(self%col(p), self%view(p))
      self%col(:) = col(1_I8B:p)
      self%view(:) = view(1_I8B:p)
      deallocate(col, view, last)

      ! With $B = (1 - F)^{-1} E$ the recoil is $\sum_i A_i r_i B_i$. As A F is symmetric this is $\sum_i A_i z_i E_i$, where
      ! $z = (1 - F)^{-1} r$ takes the same solution as B but does not depend on the illumination.
      allocate(total(nf), view(nf))
      do r = 1, 6
         view(:) = self%recoil(r, :)
         call self%solve(view, 1.0_DP, total)
         self%recoil_all(r, :) = total(:)
      end do

      return

   contains

      pure function weight(ia, ib) result(wt)
         !! Weight of a ray between two faces, in units of area
         implicit none
         integer(I4B), intent(in) :: ia !! One face
         integer(I4B), intent(in) :: ib !! The other
         real(DP)                 :: wt !! Weight

         wt = self%area(ia) / (self%area(ia) + self%area(ib)) * self%area(ib) / nray

         return
      end function weight

   end subroutine body_shape_exchange_setup


   module subroutine body_shape_exchange_bounce(self, source, reflectivity, radiosity, total, change, largest)
      !! author: David A. Minton
      !!
      !! Product of the sparse F with the flux leaving the faces. All of an iteration shares one team of threads, as waking
      !! it takes about as long as the work of a thread.
      implicit none
      ! Arguments
      class(body_shape_exchange), intent(in)    :: self
      real(DP), dimension(:),     intent(in)    :: source
      real(DP),                   intent(in)    :: reflectivity
      real(DP), dimension(:),     intent(in)    :: radiosity
      real(DP), dimension(:),     intent(inout) :: total
      real(DP),                   intent(out)   :: change
      real(DP),                   intent(out)   :: largest
      ! Internals
      integer(I4B) :: i
      integer(I8B) :: k
      real(DP)     :: s

      change = 0.0_DP
      largest = 0.0_DP
      !$omp parallel do schedule(static) default(none) private(i, k, s) &
      !$omp shared(self, source, reflectivity, radiosity, total) reduction(max:change, largest) &
      !$omp if(self%nface > PARALLEL_MIN)
      do i = 1, self%nface
         s = 0.0_DP
         do k = self%first(i), self%first(i + 1) - 1_I8B
            s = s + self%view(k) * radiosity(self%col(k))
         end do
         s = source(i) + reflectivity * s
         change = max(change, abs(s - total(i)))
         largest = max(largest, abs(s))
         total(i) = s
      end do
      !$omp end parallel do

      return
   end subroutine body_shape_exchange_bounce


   module subroutine body_shape_exchange_solve(self, source, reflectivity, total, lguess)
      !! author: David A. Minton
      !!
      !! Follows the light from bounce to bounce (Jacobi iteration), which converges because some of it escapes each time
      implicit none
      ! Arguments
      class(body_shape_exchange), intent(inout) :: self
      real(DP), dimension(:),     intent(in)    :: source
      real(DP),                   intent(in)    :: reflectivity
      real(DP), dimension(:),     intent(inout) :: total
      logical, optional,          intent(in)    :: lguess
      ! Internals
      integer(I4B) :: n
      real(DP)     :: change, largest
      logical      :: lstart

      lstart = .false.
      if (present(lguess)) lstart = lguess
      if ((reflectivity <= 0.0_DP) .or. (size(self%view) == 0)) lstart = .false.
      if (.not. lstart) total(:) = source(:)
      if ((reflectivity <= 0.0_DP) .or. (size(self%view) == 0)) return
      ! total and work take turns as the last iterate and the one before it, which the change is measured from
      self%work(:) = total(:)
      do n = 1, MAX_BOUNCE
         if (mod(n, 2) == 1) then
            call self%bounce(source, reflectivity, total, self%work, change, largest)
         else
            call self%bounce(source, reflectivity, self%work, total, change, largest)
         end if
         if (change <= TOL_BOUNCE * largest) exit
      end do
      if (mod(min(n, MAX_BOUNCE), 2) == 1) total(:) = self%work(:)

      return
   end subroutine body_shape_exchange_solve


   pure subroutine emit(mesh, nray, i, r, x, d)
      !! Start and unit direction of a ray of a face
      implicit none
      type(body_shape_mesh),     intent(in)  :: mesh !! The mesh
      integer(I4B),              intent(in)  :: nray !! Rays of each face
      integer(I4B),              intent(in)  :: i    !! The face
      integer(I4B),              intent(in)  :: r    !! Number of the ray on the face
      real(DP), dimension(NDIM), intent(out) :: x    !! Start
      real(DP), dimension(NDIM), intent(out) :: d    !! Direction
      ! Internals
      real(DP), dimension(4)    :: u
      real(DP), dimension(NDIM) :: n, e1, e2
      real(DP)                  :: s, phi

      u(:) = 0.5_DP + real(int(i - 1, I8B) * nray + r, DP) * GOLDEN(:)
      u(:) = u(:) - aint(u(:)) ! modulo(u, 1), exactly, as u > 0, without its call to fmod
      s = sqrt(u(1))
      x(:) = (1.0_DP - s) * mesh%tri(1:3, i) + s * (1.0_DP - u(2)) * mesh%tri(4:6, i) + s * u(2) * mesh%tri(7:9, i)
      n(:) = mesh%pnorm(1:3, i)
      e1(:) = mesh%tri(4:6, i) - mesh%tri(1:3, i)
      e1(:) = e1(:) / norm2(e1)
      e2(:) = cross(n, e1)
      s = sqrt(u(3))
      phi = 2 * acos(-1.0_DP) * u(4)
      d(:) = s * (cos(phi) * e1(:) + sin(phi) * e2(:)) + sqrt(1.0_DP - u(3)) * n(:)

      return
   end subroutine emit


   subroutine grow(list, n)
      !! Makes room for at least n values, keeping those there
      implicit none
      integer(I4B), dimension(:), allocatable, intent(inout) :: list !! The list
      integer(I8B),                            intent(in)    :: n    !! Values wanted
      integer(I4B), dimension(:), allocatable :: tmp

      if (size(list, kind=I8B) >= n) return
      allocate(tmp(max(n, 2_I8B * size(list, kind=I8B))))
      tmp(1:size(list, kind=I8B)) = list(:)
      call move_alloc(tmp, list)

      return
   end subroutine grow


   pure function cross(u, v) result(w)
      !! Cross product
      implicit none
      real(DP), dimension(NDIM), intent(in) :: u, v
      real(DP), dimension(NDIM)             :: w

      w(1) = u(2) * v(3) - u(3) * v(2)
      w(2) = u(3) * v(1) - u(1) * v(3)
      w(3) = u(1) * v(2) - u(2) * v(1)

      return
   end function cross

end submodule s_body_shape_exchange

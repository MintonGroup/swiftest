! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (body_shape) s_body_shape_beam
   !! author: David A. Minton
   !!
   !! The faces of a triangle mesh that a distant source of light reaches.
   !!
   !! A face is in shadow if the ray from its centroid toward the source crosses another one. All the rays of a beam are
   !! parallel, so what a ray can cross lies over one point of the plane across the beam. The faces are sorted into the
   !! cells of a square grid on that plane, and each ray is tested only against the faces of its own cell that reach
   !! farther toward the source than it starts, which takes the same few tests however large the mesh is.
   !$ use omp_lib, only : omp_get_num_threads, omp_get_thread_num
   implicit none

   integer(I4B), parameter :: PARALLEL_MIN = 1024
      !! Fewest faces worth a team of threads
   integer(I4B), parameter :: MAX_CELLS = 16
      !! Most cells per face, on average, that the grid may take. A mesh of long slivers or of very unequal faces takes
      !! more, and its rays go through the mesh's hierarchy instead.
   real(DP),     parameter :: PAD = 1.0e-9_DP
      !! Margin around each face in the grid, in units of the mesh's outer radius, that covers the rounding of the
      !! projection

contains

   module subroutine body_shape_beam_aim(self, mesh, area, dir, lshadow)
      !! author: David A. Minton
      !!
      !! The sums for the force and torque run in order, so that they do not depend on the number of threads
      implicit none
      ! Arguments
      class(body_shape_beam),    intent(inout) :: self
      type(body_shape_mesh),     intent(in)    :: mesh
      real(DP), dimension(:),    intent(in)    :: area
      real(DP), dimension(NDIM), intent(in)    :: dir
      logical,                   intent(in)    :: lshadow
      ! Internals
      integer(I4B) :: f
      real(DP)     :: w
      real(DP), dimension(NDIM) :: x

      if (self%lset .and. (self%lshadow .eqv. lshadow) .and. all(self%dir(:) == dir(:))) return
      if (.not. allocated(self%cosine)) allocate(self%cosine(mesh%nface))
      self%dir(:) = dir(:)
      self%lshadow = lshadow
      self%lset = .true.

      do f = 1, mesh%nface
         self%cosine(f) = max(0.0_DP, mesh%pnorm(1, f) * dir(1) + mesh%pnorm(2, f) * dir(2) + mesh%pnorm(3, f) * dir(3))
      end do
      if (lshadow) call beam_shadows(self, mesh)

      ! Force -sum(A cos) s and torque -sum(A cos x) x s
      w = 0.0_DP
      x(:) = 0.0_DP
      do f = 1, mesh%nface
         w = w + area(f) * self%cosine(f)
         x(:) = x(:) + area(f) * self%cosine(f) * centroid(mesh, f)
      end do
      self%force(:) = -w * dir(:)
      self%torque(1) = x(3) * dir(2) - x(2) * dir(3)
      self%torque(2) = x(1) * dir(3) - x(3) * dir(1)
      self%torque(3) = x(2) * dir(1) - x(1) * dir(2)

      return
   end subroutine body_shape_beam_aim


   subroutine beam_shadows(self, mesh)
      !! author: David A. Minton
      !!
      !! Puts out the faces turned toward the source that are in the shadow of others
      implicit none
      ! Arguments
      class(body_shape_beam), intent(inout) :: self !! The beam, with the cosine of every face
      type(body_shape_mesh),  intent(in)    :: mesh !! The mesh
      ! Internals
      integer(I4B) :: n, f, j, k, c, ix, iy, lo, hi
      integer(I8B) :: nlist
      real(DP)     :: scale, margin, depth, u, v, tt
      real(DP), dimension(NDIM) :: x, d, e1, e2
      real(DP), dimension(3)    :: a, b

      ! About as many cells as faces
      n = max(1_I4B, int(sqrt(real(mesh%nface, DP)), I4B))
      if (.not. allocated(self%span)) allocate(self%span(4, mesh%nface), self%box(5, mesh%nface), self%first(n * n + 1), &
                                               self%list(4 * mesh%nface))
      margin = PAD * mesh%r_out
      scale = 0.5_DP * n / (mesh%r_out + 2 * margin)
      d(:) = 3 * mesh%r_out * self%dir(:)

      ! Axes across the beam
      e1(:) = 0.0_DP
      e1(minloc(abs(self%dir), dim=1)) = 1.0_DP
      e1(:) = e1(:) - dot_product(e1, self%dir) * self%dir(:)
      e1(:) = e1(:) / norm2(e1)
      e2(1) = self%dir(2) * e1(3) - self%dir(3) * e1(2)
      e2(2) = self%dir(3) * e1(1) - self%dir(1) * e1(3)
      e2(3) = self%dir(1) * e1(2) - self%dir(2) * e1(1)

      nlist = 0_I8B
      !$omp parallel do schedule(static) default(none) private(f, k, a, b) shared(self, mesh, e1, e2, margin, scale, n) &
      !$omp reduction(+:nlist) if(mesh%nface > PARALLEL_MIN)
      do f = 1, mesh%nface
         do k = 1, 3
            a(k) = mesh%tri(3 * k - 2, f) * e1(1) + mesh%tri(3 * k - 1, f) * e1(2) + mesh%tri(3 * k, f) * e1(3)
            b(k) = mesh%tri(3 * k - 2, f) * e2(1) + mesh%tri(3 * k - 1, f) * e2(2) + mesh%tri(3 * k, f) * e2(3)
         end do
         self%box(1, f) = min(a(1), a(2), a(3)) - margin
         self%box(2, f) = max(a(1), a(2), a(3)) + margin
         self%box(3, f) = min(b(1), b(2), b(3)) - margin
         self%box(4, f) = max(b(1), b(2), b(3)) + margin
         do k = 1, 4
            self%span(k, f) = cell(self%box(k, f))
         end do
         do k = 1, 3
            a(k) = mesh%tri(3 * k - 2, f) * self%dir(1) + mesh%tri(3 * k - 1, f) * self%dir(2) + mesh%tri(3 * k, f) * self%dir(3)
         end do
         self%box(5, f) = max(a(1), a(2), a(3)) + margin
         nlist = nlist + int(self%span(2, f) - self%span(1, f) + 1, I8B) * (self%span(4, f) - self%span(3, f) + 1)
      end do
      !$omp end parallel do

      if (nlist > MAX_CELLS * int(mesh%nface, I8B)) then
         !$omp parallel do schedule(dynamic, 256) default(none) private(f) shared(self, mesh) if(mesh%nface > PARALLEL_MIN)
         do f = 1, mesh%nface
            if (self%cosine(f) <= 0.0_DP) cycle
            if (mesh%shadowed(f, centroid(mesh, f), self%dir)) self%cosine(f) = 0.0_DP
         end do
         !$omp end parallel do
         return
      end if

      ! Sort the faces into the cells by counting: first(c) runs from the start of cell c to that of the next as it fills.
      ! Each thread takes a strip of the grid, which gives the same lists whatever their number
      if (size(self%list) < nlist) then
         deallocate(self%list)
         allocate(self%list(nlist + nlist / 4))
      end if
      !$omp parallel default(none) private(f, j, k, c, ix, iy, lo, hi, x, u, v, depth, tt) &
      !$omp shared(self, mesh, e1, e2, d, scale, n) if(mesh%nface > PARALLEL_MIN)
      lo = 0
      hi = n - 1
      !$ lo = (n * omp_get_thread_num()) / omp_get_num_threads()
      !$ hi = (n * (omp_get_thread_num() + 1)) / omp_get_num_threads() - 1
      self%first(lo * n + 1:(hi + 1) * n) = 0
      do f = 1, mesh%nface
         do iy = max(lo, self%span(3, f)), min(hi, self%span(4, f))
            do ix = self%span(1, f), self%span(2, f)
               c = iy * n + ix + 1
               self%first(c) = self%first(c) + 1
            end do
         end do
      end do
      !$omp barrier
      !$omp single
      k = 1
      do c = 1, n * n
         k = k + self%first(c)
         self%first(c) = k
      end do
      self%first(n * n + 1) = k
      !$omp end single
      do f = mesh%nface, 1, -1
         do iy = max(lo, self%span(3, f)), min(hi, self%span(4, f))
            do ix = self%span(1, f), self%span(2, f)
               c = iy * n + ix + 1
               self%first(c) = self%first(c) - 1
               self%list(self%first(c)) = f
            end do
         end do
      end do
      !$omp barrier

      !$omp do schedule(dynamic, 1024)
      do f = 1, mesh%nface
         if (self%cosine(f) <= 0.0_DP) cycle
         x(:) = centroid(mesh, f)
         u = x(1) * e1(1) + x(2) * e1(2) + x(3) * e1(3)
         v = x(1) * e2(1) + x(2) * e2(2) + x(3) * e2(3)
         depth = x(1) * self%dir(1) + x(2) * self%dir(2) + x(3) * self%dir(3)
         c = cell(v) * n + cell(u) + 1
         do k = self%first(c), self%first(c + 1) - 1
            j = self%list(k)
            if ((self%box(5, j) < depth) .or. (self%box(1, j) > u) .or. (self%box(2, j) < u) .or. &
                (self%box(3, j) > v) .or. (self%box(4, j) < v) .or. (j == f)) cycle
            if (segment_crosses_triangle(mesh%tri(:, j), x, d, tt)) then
               self%cosine(f) = 0.0_DP
               exit
            end if
         end do
      end do
      !$omp end do
      !$omp end parallel

      return

   contains

      pure integer(I4B) function cell(p)
         !! Cell of the grid at a position along one of its axes
         implicit none
         real(DP), intent(in) :: p !! The position

         cell = min(n - 1, max(0, int((p + mesh%r_out) * scale, I4B)))

         return
      end function cell

   end subroutine beam_shadows


   pure function centroid(mesh, f) result(x)
      !! Centroid of a face
      implicit none
      type(body_shape_mesh), intent(in) :: mesh !! The mesh
      integer(I4B),          intent(in) :: f    !! The face
      real(DP), dimension(NDIM)         :: x    !! Its centroid

      x(1) = (mesh%tri(1, f) + mesh%tri(4, f) + mesh%tri(7, f)) / 3.0_DP
      x(2) = (mesh%tri(2, f) + mesh%tri(5, f) + mesh%tri(8, f)) / 3.0_DP
      x(3) = (mesh%tri(3, f) + mesh%tri(6, f) + mesh%tri(9, f)) / 3.0_DP

      return
   end function centroid

end submodule s_body_shape_beam

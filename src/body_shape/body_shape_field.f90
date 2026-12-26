! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (body_shape) s_body_shape_field
   !! author: David A. Minton
   !!
   !! The gravity of a uniform polyhedron (Werner and Scheeres 1997, Celestial Mechanics and Dynamical Astronomy 65, 313):
   !!
   !! $$ U = \frac{G\rho}{2} \sum_e \mathbf{r}_e \cdot \mathbf{E}_e \cdot \mathbf{r}_e \, L_e
   !!      - \frac{G\rho}{2} \sum_f \mathbf{r}_f \cdot \mathbf{F}_f \cdot \mathbf{r}_f \, \omega_f, \qquad
   !!    \nabla U = -G\rho \sum_e \mathbf{E}_e \mathbf{r}_e L_e + G\rho \sum_f \mathbf{F}_f \mathbf{r}_f \omega_f $$
   !!
   !! with $\mathbf{r}_e$, $\mathbf{r}_f$ from the field point to a vertex of the edge or face,
   !! $L_e = \ln((r_1 + r_2 + e) / (r_1 + r_2 - e))$ and the face's solid angle
   !! $\omega_f = 2 \arctan(\mathbf{r}_1 \cdot \mathbf{r}_2 \times \mathbf{r}_3 / (r_1 r_2 r_3 + r_1 \mathbf{r}_2 \cdot
   !! \mathbf{r}_3 + r_2 \mathbf{r}_3 \cdot \mathbf{r}_1 + r_3 \mathbf{r}_1 \cdot \mathbf{r}_2))$ (their eqs. 15, 16, 27).
   !! $U > 0$ and $\nabla U$ is the acceleration. The form holds outside, on and inside the body.
   !!
   !! The points are evaluated NLANE at a time, one per SIMD lane: each element's data is loaded once and broadcast to the
   !! lanes, which then run with contiguous loads only. The distances from the points to the vertices are computed once
   !! and shared by the edges and faces. The logarithm and arctangent are the branch-free ones of body_shape_vmath.inc,
   !! whose vector versions the loops call.
   implicit none

   integer(I4B), parameter :: NLANE = 8
      !! Points evaluated together, one per SIMD lane

   real(DP), dimension(:,:), allocatable :: dist_saved
      !! Distances from the points of a batch to the vertices (NLANE, nvert), kept by each thread between calls
   !$omp threadprivate(dist_saved)

contains

   module subroutine body_shape_field_setup(self, vert, face, ierr, errmsg)
      !! author: David A. Minton
      !!
      !! Finds a mesh's edges, pairing the sides of its faces, and computes the face and edge dyads, the edge lengths, the
      !! volume, its second moments and the outer radius. The mesh must be closed, manifold and wound counter-clockwise seen from outside.
      implicit none
      ! Arguments
      class(body_shape_field),      intent(inout) :: self
      real(DP),     dimension(:,:), intent(in)    :: vert
      integer(I4B), dimension(:,:), intent(in)    :: face
      integer(I4B),                 intent(out)   :: ierr
      character(len=*),             intent(out)   :: errmsg
      ! Internals
      integer(I4B) :: nv, nf, ne, f, k, i, ia, ib, fa, fb, ka, kb
      integer(I8B), dimension(:), allocatable :: key
      integer(I4B), dimension(:), allocatable :: order
      real(DP), dimension(NDIM) :: a, b, c, n
      real(DP), dimension(NDIM, NDIM) :: ed
      real(DP), dimension(:,:), allocatable :: fnorm
      real(DP) :: area2, det

      ierr = 0
      errmsg = ""
      nv = size(vert, 2)
      nf = size(face, 2)
      self%nvert = nv
      self%nface = nf
      self%vert = vert
      self%face = face
      self%r_out = sqrt(maxval(sum(vert(:,:)**2, dim=1)))

      ! Face normals and dyads, and the volume and its second moments from the signed tetrahedra on the origin: for the
      ! tetrahedron (0, a, b, c), the integral of x x^T is det (a a^T + b b^T + c c^T + s s^T) / 120, with s = a + b + c
      allocate(fnorm(NDIM, nf))
      if (allocated(self%fdyad)) deallocate(self%fdyad)
      allocate(self%fdyad(6, nf))
      self%volume = 0.0_DP
      self%second_moment(:,:) = 0.0_DP
      do f = 1, nf
         a(:) = vert(:, face(1, f))
         b(:) = vert(:, face(2, f))
         c(:) = vert(:, face(3, f))
         n(:) = cross(b - a, c - a)
         area2 = norm2(n)
         if (area2 <= 0.0_DP) then
            ierr = 1
            write(errmsg, '(A,I0)') "the mesh has a face with no area: face ", f
            return
         end if
         n(:) = n(:) / area2
         fnorm(:, f) = n(:)
         self%fdyad(:, f) = [n(1) * n(1), n(2) * n(2), n(3) * n(3), n(1) * n(2), n(2) * n(3), n(3) * n(1)]
         det = dot_product(a, cross(b, c))
         self%volume = self%volume + det / 6.0_DP
         n(:) = a(:) + b(:) + c(:)
         do i = 1, NDIM
            self%second_moment(:, i) = self%second_moment(:, i) &
                                       + det * (a(:) * a(i) + b(:) * b(i) + c(:) * c(i) + n(:) * n(i)) / 120.0_DP
         end do
      end do
      if (self%volume <= 0.0_DP) then
         ierr = 1
         errmsg = "the mesh encloses no volume: it must be wound counter-clockwise seen from outside"
         return
      end if

      ! The edges: the directed sides of the faces, paired by their sorted vertices
      if (mod(3 * nf, 2) /= 0) then
         ierr = 1
         errmsg = "the mesh is not closed"
         return
      end if
      allocate(key(3 * nf), order(3 * nf))
      do f = 1, nf
         do k = 1, 3
            ia = face(k, f)
            ib = face(mod(k, 3) + 1, f)
            key(3 * (f - 1) + k) = int(min(ia, ib), I8B) * int(nv + 1, I8B) + int(max(ia, ib), I8B)
         end do
      end do
      call body_shape_sort_index(key, order)
      ne = 3 * nf / 2
      self%nedge = ne
      if (allocated(self%edge)) deallocate(self%edge)
      if (allocated(self%edyad)) deallocate(self%edyad)
      if (allocated(self%elen)) deallocate(self%elen)
      allocate(self%edge(2, ne), self%edyad(6, ne), self%elen(ne))
      do i = 1, ne
         ia = order(2 * i - 1)
         ib = order(2 * i)
         if (key(ia) /= key(ib)) then
            ierr = 1
            errmsg = "the mesh is not closed: an edge belongs to only one face"
            return
         end if
         if (i < ne) then
            if (key(order(2 * i + 1)) == key(ia)) then
               ierr = 1
               errmsg = "the mesh is not manifold: an edge belongs to more than two faces"
               return
            end if
         end if
         fa = (ia - 1) / 3 + 1
         ka = mod(ia - 1, 3) + 1
         fb = (ib - 1) / 3 + 1
         kb = mod(ib - 1, 3) + 1
         if (face(ka, fa) == face(kb, fb)) then
            ierr = 1
            errmsg = "the mesh is not wound consistently: two faces traverse an edge in the same direction"
            return
         end if
         ! The edge as face A traverses it, from its vertex ka to the next
         self%edge(1, i) = face(ka, fa)
         self%edge(2, i) = face(mod(ka, 3) + 1, fa)
         a(:) = vert(:, self%edge(2, i)) - vert(:, self%edge(1, i))
         self%elen(i) = norm2(a)
         ! E_e = n_A n_A,e^T + n_B n_B,e^T, with n_X,e the outward normal of the edge in the plane of face X: the edge's
         ! direction as that face traverses it, crossed with the face's normal. Face B traverses it the other way.
         b(:) = cross(a, fnorm(:, fa))
         b(:) = b(:) / norm2(b)
         c(:) = cross(-a, fnorm(:, fb))
         c(:) = c(:) / norm2(c)
         do k = 1, NDIM
            ed(:, k) = fnorm(:, fa) * b(k) + fnorm(:, fb) * c(k)
         end do
         self%edyad(:, i) = [ed(1, 1), ed(2, 2), ed(3, 3), 0.5_DP * (ed(1, 2) + ed(2, 1)), 0.5_DP * (ed(2, 3) + ed(3, 2)), &
                             0.5_DP * (ed(3, 1) + ed(1, 3))]
      end do

      return
   end subroutine body_shape_field_setup


   module subroutine body_shape_field_points(self, grho, x, acc, pot)
      !! author: David A. Minton
      !!
      !! The field at a set of points, NLANE at a time. Outside a parallel region the batches are spread statically over the
      !! threads (each costs the same); each thread keeps its work space between calls.
      !$ use omp_lib, only: omp_in_parallel
      implicit none
      ! Arguments
      class(body_shape_field),  intent(in)  :: self
      real(DP),                 intent(in)  :: grho
      real(DP), dimension(:,:), intent(in)  :: x
      real(DP), dimension(:,:), intent(out) :: acc
      real(DP), dimension(:),   intent(out) :: pot
      ! Internals
      integer(I4B) :: n, nbatch, ib, nb, l, k
      real(DP), dimension(NLANE, NDIM) :: xl, al
      real(DP), dimension(NLANE) :: pl
      logical :: lpar

      n = size(x, 2)
      if (n == 0) return
      nbatch = (n + NLANE - 1) / NLANE
      lpar = nbatch > 1
      !$ lpar = lpar .and. (.not. omp_in_parallel())
      !$omp parallel do default(shared) private(ib, nb, l, k, xl, al, pl) schedule(static) if(lpar)
      do ib = 1, nbatch
         if (allocated(dist_saved)) then
            if (size(dist_saved, 2) /= self%nvert) deallocate(dist_saved)
         end if
         if (.not. allocated(dist_saved)) allocate(dist_saved(NLANE, self%nvert))
         nb = min(NLANE, n - (ib - 1) * NLANE)
         do l = 1, nb
            xl(l, :) = x(:, (ib - 1) * NLANE + l)
         end do
         call field_batch(self, grho, nb, xl, al, pl, dist_saved)
         do l = 1, nb
            k = (ib - 1) * NLANE + l
            acc(:, k) = al(l, :)
            pot(k) = pl(l)
         end do
      end do
      !$omp end parallel do

      return
   end subroutine body_shape_field_points


   subroutine field_batch(mesh, grho, nb, x, acc, pot, dist)
      !! author: David A. Minton
      !!
      !! The field at up to NLANE points at once, one per SIMD lane. Lanes past nb repeat the last point.
      implicit none
      ! Arguments
      type(body_shape_field),           intent(in)    :: mesh !! The field
      real(DP),                         intent(in)    :: grho !! $G \rho$
      integer(I4B),                     intent(in)    :: nb   !! Number of points (at most NLANE)
      real(DP), dimension(NLANE, NDIM), intent(in)    :: x    !! Field points
      real(DP), dimension(NLANE, NDIM), intent(out)   :: acc  !! Accelerations
      real(DP), dimension(NLANE),       intent(out)   :: pot  !! Potentials
      real(DP), dimension(:,:),         intent(inout) :: dist !! Work space (NLANE, nvert)
      ! Internals
      integer(I4B) :: i, j, k, l, a, b, c
      real(DP), dimension(NLANE) :: x1, x2, x3, u, ax, ay, az
      real(DP) :: v1, v2, v3, el, ex, ey, ez, rx, ry, rz, sx, sy, sz, tx, ty, tz, num, den, om, len
      real(DP) :: d11, d22, d33, d12, d23, d31, va1, va2, va3, vb1, vb2, vb3, vc1, vc2, vc3

      do l = 1, NLANE
         x1(l) = x(min(l, nb), 1)
         x2(l) = x(min(l, nb), 2)
         x3(l) = x(min(l, nb), 3)
         u(l) = 0.0_DP
         ax(l) = 0.0_DP
         ay(l) = 0.0_DP
         az(l) = 0.0_DP
      end do

      do i = 1, mesh%nvert
         v1 = mesh%vert(1, i)
         v2 = mesh%vert(2, i)
         v3 = mesh%vert(3, i)
         !$omp simd
         do l = 1, NLANE
            dist(l, i) = sqrt((v1 - x1(l))**2 + (v2 - x2(l))**2 + (v3 - x3(l))**2)
         end do
      end do

      do k = 1, mesh%nedge
         i = mesh%edge(1, k)
         j = mesh%edge(2, k)
         v1 = mesh%vert(1, i)
         v2 = mesh%vert(2, i)
         v3 = mesh%vert(3, i)
         len = mesh%elen(k)
         d11 = mesh%edyad(1, k)
         d22 = mesh%edyad(2, k)
         d33 = mesh%edyad(3, k)
         d12 = mesh%edyad(4, k)
         d23 = mesh%edyad(5, k)
         d31 = mesh%edyad(6, k)
         !$omp simd private(rx, ry, rz, el, ex, ey, ez)
         do l = 1, NLANE
            rx = v1 - x1(l)
            ry = v2 - x2(l)
            rz = v3 - x3(l)
            el = vm_log_ratio(len / (dist(l, i) + dist(l, j)))
            ex = d11 * rx + d12 * ry + d31 * rz
            ey = d12 * rx + d22 * ry + d23 * rz
            ez = d31 * rx + d23 * ry + d33 * rz
            u(l) = u(l) + (rx * ex + ry * ey + rz * ez) * el
            ax(l) = ax(l) - ex * el
            ay(l) = ay(l) - ey * el
            az(l) = az(l) - ez * el
         end do
      end do

      do k = 1, mesh%nface
         a = mesh%face(1, k)
         b = mesh%face(2, k)
         c = mesh%face(3, k)
         va1 = mesh%vert(1, a)
         va2 = mesh%vert(2, a)
         va3 = mesh%vert(3, a)
         vb1 = mesh%vert(1, b)
         vb2 = mesh%vert(2, b)
         vb3 = mesh%vert(3, b)
         vc1 = mesh%vert(1, c)
         vc2 = mesh%vert(2, c)
         vc3 = mesh%vert(3, c)
         d11 = mesh%fdyad(1, k)
         d22 = mesh%fdyad(2, k)
         d33 = mesh%fdyad(3, k)
         d12 = mesh%fdyad(4, k)
         d23 = mesh%fdyad(5, k)
         d31 = mesh%fdyad(6, k)
         !$omp simd private(rx, ry, rz, sx, sy, sz, tx, ty, tz, num, den, om, ex, ey, ez)
         do l = 1, NLANE
            rx = va1 - x1(l)
            ry = va2 - x2(l)
            rz = va3 - x3(l)
            sx = vb1 - x1(l)
            sy = vb2 - x2(l)
            sz = vb3 - x3(l)
            tx = vc1 - x1(l)
            ty = vc2 - x2(l)
            tz = vc3 - x3(l)
            num = rx * (sy * tz - sz * ty) + ry * (sz * tx - sx * tz) + rz * (sx * ty - sy * tx)
            den = dist(l, a) * dist(l, b) * dist(l, c) + dist(l, a) * (sx * tx + sy * ty + sz * tz) &
                  + dist(l, b) * (tx * rx + ty * ry + tz * rz) + dist(l, c) * (rx * sx + ry * sy + rz * sz)
            om = 2.0_DP * vm_atan2(num, den)
            ex = d11 * rx + d12 * ry + d31 * rz
            ey = d12 * rx + d22 * ry + d23 * rz
            ez = d31 * rx + d23 * ry + d33 * rz
            u(l) = u(l) - (rx * ex + ry * ey + rz * ez) * om
            ax(l) = ax(l) + ex * om
            ay(l) = ay(l) + ey * om
            az(l) = az(l) + ez * om
         end do
      end do

      do l = 1, NLANE
         pot(l) = 0.5_DP * grho * u(l)
         acc(l, 1) = grho * ax(l)
         acc(l, 2) = grho * ay(l)
         acc(l, 3) = grho * az(l)
      end do

      return
   end subroutine field_batch

   pure function cross(u, v) result(w)
      !! Cross product
      implicit none
      real(DP), dimension(NDIM), intent(in) :: u !! First vector
      real(DP), dimension(NDIM), intent(in) :: v !! Second vector
      real(DP), dimension(NDIM)             :: w !! u x v

      w(1) = u(2) * v(3) - u(3) * v(2)
      w(2) = u(3) * v(1) - u(1) * v(3)
      w(3) = u(1) * v(2) - u(2) * v(1)

      return
   end function cross


   include "body_shape_vmath.inc"

end submodule s_body_shape_field

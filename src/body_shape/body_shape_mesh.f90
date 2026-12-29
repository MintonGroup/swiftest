! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (body_shape) s_body_shape_mesh
   !! author: David A. Minton
   !!
   !! Collision queries against a closed triangle mesh.
   !!
   !! The exact signed distance takes the closest point on the nearest face, found through a bounding volume hierarchy,
   !! and its sign from the angle-weighted pseudonormal of the feature (face, side or vertex) that point lies on, which is
   !! exact for a closed, outward-wound mesh (Baerentzen and Aanaes 2005, IEEE TVCG 11, 243). A mesh that folds over
   !! itself (a face turned back over its neighbours, as in parts of some high-resolution shape models) breaks the
   !! pseudonormals near the fold: there the sign is taken instead from the parity of the number of faces a ray to a
   !! point outside the mesh crosses, which a fold changes by two.
   !!
   !! The trilinear interpolation of samples of the distance on a grid of spacing h is within $\frac{\sqrt 3}{2} h$ of it,
   !! as the distance is 1-Lipschitz; with the spheres about the origin that hold the mesh and that it holds, that bounds
   !! the distance cheaply nearly everywhere.
   implicit none

   integer(I4B), parameter :: LEAF_SIZE = 4       !! Most faces in a leaf of the hierarchy
   integer(I4B), parameter :: STACK_SIZE = 64     !! Depth of the traversal stacks
   integer(I4B), parameter :: MAX_ADVANCE = 1000  !! Most conservative-advancement steps of a swept sphere
   real(DP),     parameter :: FOLD_NORM = 0.45_DP !! A side whose pseudonormal (the sum of its faces' unit normals) is
                                                  !! shorter than this is folded: the normals are more than about 154
                                                  !! degrees apart
   real(DP),     parameter :: TINY_STEP = 1.0e-200_DP
      !! A component of a segment's step smaller than this counts as this, which keeps its inverse finite
   real(DP),     parameter :: BOX_MARGIN = 8 * epsilon(1.0_DP)
      !! Relative margin on where a segment enters and leaves a box, for the rounding of the test
   real(DP), dimension(NDIM), parameter :: RAY_DIR = [0.5345224838248488_DP, 0.6681531047810609_DP, &
                                                      0.5175491695067657_DP] !! Unit direction of the parity rays, off
                                                                             !! the axes and the diagonals

contains

   module subroutine body_shape_mesh_setup(self, vert, face, ncell, ierr, errmsg)
      !! author: David A. Minton
      !!
      !! Builds the pseudonormals (from the faces' normals, shared by the faces of each edge), the hierarchy (median splits
      !! of the face centroids along the longest axis) and the distance grid. Fails on a mesh that is not closed and
      !! consistently wound: every edge must be shared by exactly two faces that traverse it in opposite directions.
      implicit none
      ! Arguments
      class(body_shape_mesh),       intent(inout) :: self
      real(DP),     dimension(:,:), intent(in)    :: vert
      integer(I4B), dimension(:,:), intent(in)    :: face
      integer(I4B),                 intent(in)    :: ncell
      integer(I4B),                 intent(out)   :: ierr
      character(len=*),             intent(out)   :: errmsg
      ! Internals
      integer(I4B) :: nf, nv, ne, i, k, f, v, va, vb, ix, iy, iz
      integer(I4B), dimension(:),   allocatable :: order, side_face, side_k, edge_of
      integer(I8B), dimension(:),   allocatable :: key
      integer(I4B), dimension(:,:), allocatable :: fedge
      real(DP),     dimension(:,:), allocatable :: fnorm, cen, enorm, vnorm
      logical,      dimension(:),   allocatable :: lvfold
      real(DP),     dimension(NDIM) :: a, b, c, lo, hi, x
      real(DP)                      :: ang, vol, s0

      ierr = 0
      errmsg = ""
      nv = size(vert, 2)
      nf = size(face, 2)
      if ((nf < 4) .or. (nv < 4)) then
         ierr = 1
         errmsg = "a mesh needs at least 4 vertices and 4 faces"
         return
      end if
      if ((minval(face) < 1) .or. (maxval(face) > nv)) then
         ierr = 1
         errmsg = "a face refers to a vertex that does not exist"
         return
      end if
      self%nface = nf

      ! Face normals, and the volume, which must be positive for an outward-wound mesh
      allocate(fnorm(NDIM, nf))
      vol = 0.0_DP
      do f = 1, nf
         a(:) = vert(:, face(1, f))
         b(:) = vert(:, face(2, f))
         c(:) = vert(:, face(3, f))
         x(:) = cross(b - a, c - a)
         if (norm2(x) <= 0.0_DP) then
            ierr = 1
            write(errmsg, '(A,I0,A)') "face ", f, " has no area"
            return
         end if
         fnorm(:, f) = x(:) / norm2(x)
         vol = vol + dot_product(a, cross(b, c)) / 6.0_DP
      end do
      if (vol <= 0.0_DP) then
         ierr = 1
         errmsg = "the mesh encloses no volume: it must be wound counter-clockwise seen from outside"
         return
      end if

      ! The edges: the directed sides of the faces, paired by their sorted vertices
      allocate(key(3 * nf), side_face(3 * nf), side_k(3 * nf), order(3 * nf))
      do f = 1, nf
         do k = 1, 3
            va = face(k, f)
            vb = face(mod(k, 3) + 1, f)
            i = 3 * (f - 1) + k
            key(i) = int(min(va, vb), I8B) * int(nv + 1, I8B) + int(max(va, vb), I8B)
            side_face(i) = f
            side_k(i) = k
         end do
      end do
      call body_shape_sort_index(key, order)
      if (mod(3 * nf, 2) /= 0) then
         ierr = 1
         errmsg = "the mesh is not closed"
         return
      end if
      ne = 3 * nf / 2
      allocate(fedge(3, nf), edge_of(ne), enorm(NDIM, ne))
      enorm(:,:) = 0.0_DP
      do i = 1, ne
         va = order(2 * i - 1)
         vb = order(2 * i)
         if (key(va) /= key(vb)) then
            ierr = 1
            errmsg = "the mesh is not closed: an edge belongs to only one face"
            return
         end if
         if (i < ne) then
            if (key(order(2 * i + 1)) == key(va)) then
               ierr = 1
               errmsg = "the mesh is not manifold: an edge belongs to more than two faces"
               return
            end if
         end if
         ! The two faces must traverse the edge in opposite directions
         if (face(side_k(va), side_face(va)) == face(side_k(vb), side_face(vb))) then
            ierr = 1
            errmsg = "the mesh is not wound consistently: two faces traverse an edge in the same direction"
            return
         end if
         fedge(side_k(va), side_face(va)) = i
         fedge(side_k(vb), side_face(vb)) = i
         edge_of(i) = va
      end do

      ! Pseudonormals: each side's is the sum of its two faces' normals, each vertex's the angle-weighted sum of its faces'
      allocate(vnorm(NDIM, nv))
      vnorm(:,:) = 0.0_DP
      do f = 1, nf
         do k = 1, 3
            enorm(:, fedge(k, f)) = enorm(:, fedge(k, f)) + fnorm(:, f)
            a(:) = vert(:, face(k, f))
            b(:) = vert(:, face(mod(k, 3) + 1, f)) - a(:)
            c(:) = vert(:, face(mod(k + 1, 3) + 1, f)) - a(:)
            ang = atan2(norm2(cross(b, c)), dot_product(b, c))
            vnorm(:, face(k, f)) = vnorm(:, face(k, f)) + ang * fnorm(:, f)
         end do
      end do

      ! Folds: the vertices of folded sides, whose faces' pseudonormals cannot be trusted
      allocate(lvfold(nv))
      lvfold(:) = .false.
      self%nfold = 0
      do i = 1, ne
         if (norm2(enorm(:, i)) < FOLD_NORM) then
            self%nfold = self%nfold + 1
            f = side_face(edge_of(i))
            k = side_k(edge_of(i))
            lvfold(face(k, f)) = .true.
            lvfold(face(mod(k, 3) + 1, f)) = .true.
         end if
      end do

      ! The hierarchy
      deallocate(order)
      allocate(order(nf), cen(NDIM, nf))
      do f = 1, nf
         order(f) = f
         cen(:, f) = (vert(:, face(1, f)) + vert(:, face(2, f)) + vert(:, face(3, f))) / 3.0_DP
      end do
      if (allocated(self%nbox)) deallocate(self%nbox, self%nchild, self%nfirst, self%ncount)
      allocate(self%nbox(6, 2 * nf), self%nchild(2 * nf), self%nfirst(2 * nf), self%ncount(2 * nf))
      self%nnode = 1
      call build_node(1, 1, nf)

      if (allocated(self%fid)) deallocate(self%fid, self%tri, self%pnorm, self%suspect)
      allocate(self%fid(nf), self%tri(9, nf), self%pnorm(21, nf), self%suspect(nf))
      do i = 1, nf
         f = order(i)
         self%fid(i) = f
         self%suspect(i) = any(lvfold(face(:, f)))
         do k = 1, 3
            v = face(k, f)
            self%tri(3 * k - 2 : 3 * k, i) = vert(:, v)
            self%pnorm(3 * k + 1 : 3 * k + 3, i) = enorm(:, fedge(k, f))
            self%pnorm(3 * k + 10 : 3 * k + 12, i) = vnorm(:, v)
         end do
         self%pnorm(1:3, i) = fnorm(:, f)
      end do

      ! Spheres about the origin
      self%r_out = maxval(norm2(vert, dim=1))
      self%ngrid(:) = 0
      s0 = signed_distance_bvh(self, [0.0_DP, 0.0_DP, 0.0_DP])
      self%r_in = max(-s0, 0.0_DP)

      ! Distance grid, with a margin of two cells around the bounding box
      if (allocated(self%sdf)) deallocate(self%sdf)
      if (ncell > 0) then
         lo(:) = minval(vert, dim=2)
         hi(:) = maxval(vert, dim=2)
         self%gh = maxval(hi - lo) / ncell
         self%gmin(:) = lo(:) - 2 * self%gh
         self%ngrid(:) = ceiling((hi(:) - lo(:)) / self%gh) + 5
         self%gerr = 0.5_DP * sqrt(3.0_DP) * self%gh
         allocate(self%sdf(self%ngrid(1), self%ngrid(2), self%ngrid(3)))
         !$omp parallel do collapse(2) schedule(dynamic) default(private) shared(self)
         do iz = 1, self%ngrid(3)
            do iy = 1, self%ngrid(2)
               do ix = 1, self%ngrid(1)
                  x(:) = self%gmin(:) + self%gh * [ix - 1, iy - 1, iz - 1]
                  self%sdf(ix, iy, iz) = signed_distance_bvh(self, x)
               end do
            end do
         end do
         !$omp end parallel do
      end if

      return

   contains

      recursive subroutine build_node(node, ifirst, ilast)
         !! Bounds the faces order(ifirst:ilast) and splits them at the median centroid along the longest axis
         implicit none
         integer(I4B), intent(in) :: node   !! The node
         integer(I4B), intent(in) :: ifirst !! First of its faces
         integer(I4B), intent(in) :: ilast  !! Last of its faces
         integer(I4B) :: j, kk, ax, mid, left
         real(DP), dimension(NDIM) :: blo, bhi, clo, chi

         blo(:) = huge(1.0_DP)
         bhi(:) = -huge(1.0_DP)
         clo(:) = huge(1.0_DP)
         chi(:) = -huge(1.0_DP)
         do j = ifirst, ilast
            do kk = 1, 3
               blo(:) = min(blo(:), vert(:, face(kk, order(j))))
               bhi(:) = max(bhi(:), vert(:, face(kk, order(j))))
            end do
            clo(:) = min(clo(:), cen(:, order(j)))
            chi(:) = max(chi(:), cen(:, order(j)))
         end do
         self%nbox(1:3, node) = blo(:)
         self%nbox(4:6, node) = bhi(:)
         ax = maxloc(chi - clo, dim=1)
         if ((ilast - ifirst + 1 <= LEAF_SIZE) .or. (chi(ax) <= clo(ax))) then
            self%nchild(node) = 0
            self%nfirst(node) = ifirst
            self%ncount(node) = ilast - ifirst + 1
            return
         end if
         mid = (ifirst + ilast) / 2
         call select_nth(order(ifirst:ilast), cen(ax, :), mid - ifirst + 1)
         left = self%nnode + 1
         self%nnode = self%nnode + 2
         self%nchild(node) = left
         self%nfirst(node) = 0
         self%ncount(node) = 0
         call build_node(left, ifirst, mid)
         call build_node(left + 1, mid + 1, ilast)

         return
      end subroutine build_node

   end subroutine body_shape_mesh_setup


   module function body_shape_mesh_distance(self, x) result(s)
      !! author: David A. Minton
      !!
      !! Exact signed distance through the hierarchy
      implicit none
      ! Arguments
      class(body_shape_mesh),    intent(in) :: self
      real(DP), dimension(NDIM), intent(in) :: x
      real(DP)                              :: s

      s = signed_distance_bvh(self, x)

      return
   end function body_shape_mesh_distance


   module subroutine body_shape_mesh_bounds(self, x, slo, shi)
      !! author: David A. Minton
      !!
      !! Bounds from the grid (interpolated value plus or minus gerr), from the outer sphere ($s \ge r - r_\mathrm{out}$)
      !! and from the inner sphere ($s \le r - r_\mathrm{in}$)
      implicit none
      ! Arguments
      class(body_shape_mesh),    intent(in)  :: self
      real(DP), dimension(NDIM), intent(in)  :: x
      real(DP),                  intent(out) :: slo
      real(DP),                  intent(out) :: shi
      ! Internals
      real(DP)                      :: r, sg
      real(DP),     dimension(NDIM) :: u, f
      integer(I4B), dimension(NDIM) :: i0

      r = norm2(x)
      slo = r - self%r_out
      shi = r + self%r_out
      if (r < self%r_in) shi = r - self%r_in
      if (self%ngrid(1) == 0) return
      u(:) = (x(:) - self%gmin(:)) / self%gh
      if (any(u < 0.0_DP) .or. any(u >= self%ngrid - 1)) then
         ! Outside the grid, which holds the mesh: at least as far from the surface as from the grid's box
         slo = max(slo, norm2(max(-u, 0.0_DP, u - (self%ngrid - 1))) * self%gh)
         return
      end if
      i0(:) = int(u) + 1
      f(:) = u(:) - (i0(:) - 1)
      sg = (1.0_DP - f(3)) * ((1.0_DP - f(2)) * ((1.0_DP - f(1)) * self%sdf(i0(1),     i0(2),     i0(3))       &
                                                          + f(1)  * self%sdf(i0(1) + 1, i0(2),     i0(3)))      &
                                       + f(2)  * ((1.0_DP - f(1)) * self%sdf(i0(1),     i0(2) + 1, i0(3))       &
                                                          + f(1)  * self%sdf(i0(1) + 1, i0(2) + 1, i0(3))))     &
                    + f(3)  * ((1.0_DP - f(2)) * ((1.0_DP - f(1)) * self%sdf(i0(1),     i0(2),     i0(3) + 1)   &
                                                          + f(1)  * self%sdf(i0(1) + 1, i0(2),     i0(3) + 1))  &
                                       + f(2)  * ((1.0_DP - f(1)) * self%sdf(i0(1),     i0(2) + 1, i0(3) + 1)   &
                                                          + f(1)  * self%sdf(i0(1) + 1, i0(2) + 1, i0(3) + 1)))
      slo = max(slo, sg - self%gerr)
      shi = min(shi, sg + self%gerr)

      return
   end subroutine body_shape_mesh_bounds


   module function body_shape_mesh_segment_hit(self, p0, p1, radius, t, dev) result(lhit)
      !! author: David A. Minton
      !!
      !! Swept test. For a point, the first face the segment crosses, through the hierarchy. For a sphere, conservative
      !! advancement along the segment by the exact distance, which never steps past a contact. With dev, the sphere is
      !! grown by it.
      implicit none
      ! Arguments
      class(body_shape_mesh),    intent(in)           :: self
      real(DP), dimension(NDIM), intent(in)           :: p0
      real(DP), dimension(NDIM), intent(in)           :: p1
      real(DP),                  intent(in)           :: radius
      real(DP),                  intent(out)          :: t
      real(DP),                  intent(in), optional :: dev
      logical                                         :: lhit
      ! Internals
      real(DP)                  :: slo0, shi0, slo1, shi1, len, s, tol, reff
      real(DP), dimension(NDIM) :: d
      integer(I4B)              :: ib, it

      reff = radius
      if (present(dev)) reff = radius + max(dev, 0.0_DP)
      t = 1.0_DP
      lhit = .false.
      d(:) = p1(:) - p0(:)
      len = norm2(d)
      call self%bounds(p0, slo0, shi0)
      call self%bounds(p1, slo1, shi1)
      if ((min(slo0, slo1) > reff) .and. (0.5_DP * (slo0 + slo1 - len) > reff)) return

      s = signed_distance_bvh(self, p0)
      if (s <= reff) then
         t = 0.0_DP
         lhit = .true.
         return
      end if
      if (len <= 0.0_DP) return

      if (reff <= 0.0_DP) then
         call segment_bvh(self, p0, d, .false., t, ib)
         lhit = (ib > 0)
         if (.not. lhit) t = 1.0_DP
         return
      end if

      tol = 1.0e-9_DP * max(reff, self%r_out)
      t = 0.0_DP
      do it = 1, MAX_ADVANCE
         t = t + (s - reff) / len
         if (t > 1.0_DP) then
            t = 1.0_DP
            return
         end if
         s = signed_distance_bvh(self, p0 + t * d)
         if (s - reff <= tol) then
            lhit = .true.
            return
         end if
      end do
      ! Not converged: a pass that grazes the surface for the whole segment. Count it as a contact, which errs on the
      ! side of the shape being there
      lhit = .true.

      return
   end function body_shape_mesh_segment_hit


   function signed_distance_bvh(mesh, x) result(s)
      !! Nearest face by depth-first traversal, nearer child first, pruning boxes farther than the best face so far
      implicit none
      type(body_shape_mesh),     intent(in) :: mesh !! The mesh
      real(DP), dimension(NDIM), intent(in) :: x    !! The point
      real(DP)                              :: s    !! Signed distance
      ! Internals
      integer(I4B), dimension(STACK_SIZE) :: stack
      real(DP),     dimension(STACK_SIZE) :: dstack
      integer(I4B)                        :: nstack, node, i, feat, fbest, featbest, c1
      real(DP)                            :: best, d2, da, db
      real(DP),     dimension(NDIM)       :: cp, cpbest, pn

      best = huge(1.0_DP)
      fbest = 1
      featbest = 0
      cpbest(:) = x(:)
      nstack = 1
      stack(1) = 1
      dstack(1) = box_dist2(mesh%nbox(:, 1), x)
      do while (nstack > 0)
         node = stack(nstack)
         d2 = dstack(nstack)
         nstack = nstack - 1
         if (d2 >= best) cycle
         if (mesh%nchild(node) == 0) then
            do i = mesh%nfirst(node), mesh%nfirst(node) + mesh%ncount(node) - 1
               call closest_on_triangle(x, mesh%tri(1:3, i), mesh%tri(4:6, i), mesh%tri(7:9, i), cp, feat)
               d2 = sum((x - cp)**2)
               if (d2 < best) then
                  best = d2
                  fbest = i
                  featbest = feat
                  cpbest(:) = cp(:)
               end if
            end do
         else
            c1 = mesh%nchild(node)
            da = box_dist2(mesh%nbox(:, c1), x)
            db = box_dist2(mesh%nbox(:, c1 + 1), x)
            ! Push the farther child first, so the nearer one is searched first
            if (da <= db) then
               call push(c1 + 1, db)
               call push(c1, da)
            else
               call push(c1, da)
               call push(c1 + 1, db)
            end if
         end if
      end do

      select case (featbest)
      case (0)
         pn(:) = mesh%pnorm(1:3, fbest)
      case (1:3)
         pn(:) = mesh%pnorm(3 * featbest + 1 : 3 * featbest + 3, fbest)
      case default
         pn(:) = mesh%pnorm(3 * (featbest - 3) + 10 : 3 * (featbest - 3) + 12, fbest)
      end select
      s = sqrt(best)
      if (mesh%suspect(fbest)) then
         if (mod(ray_crossings(mesh, x), 2) == 1) s = -s
      else if (dot_product(x - cpbest, pn) < 0.0_DP) then
         s = -s
      end if

      return

   contains

      subroutine push(nd, dd)
         !! Push a node onto the stack, unless its box is already farther than the best face
         implicit none
         integer(I4B), intent(in) :: nd !! Node
         real(DP),     intent(in) :: dd !! Squared distance to its box

         if (dd >= best) return
         nstack = nstack + 1
         stack(nstack) = nd
         dstack(nstack) = dd

         return
      end subroutine push

   end function signed_distance_bvh


   pure function box_dist2(box, x) result(d2)
      !! Squared distance from a point to a box (0 inside it)
      implicit none
      real(DP), dimension(6),    intent(in) :: box !! Low corner, high corner
      real(DP), dimension(NDIM), intent(in) :: x   !! The point
      real(DP)                              :: d2

      d2 = sum(max(box(1:3) - x(:), 0.0_DP, x(:) - box(4:6))**2)

      return
   end function box_dist2


   pure subroutine closest_on_triangle(p, a, b, c, q, feat)
      !! Closest point on triangle abc to p (Ericson 2005, Real-Time Collision Detection, sec. 5.1.5), and the feature it
      !! lies on: 0 the face, 1-3 side k (from vertex k to k+1), 4-6 vertex k-3
      implicit none
      real(DP), dimension(NDIM), intent(in)  :: p    !! The point
      real(DP), dimension(NDIM), intent(in)  :: a    !! First vertex
      real(DP), dimension(NDIM), intent(in)  :: b    !! Second vertex
      real(DP), dimension(NDIM), intent(in)  :: c    !! Third vertex
      real(DP), dimension(NDIM), intent(out) :: q    !! Closest point
      integer(I4B),              intent(out) :: feat !! Feature of the triangle that q lies on
      real(DP), dimension(NDIM) :: ab, ac, ap, bp, cp
      real(DP)                  :: d1, d2, d3, d4, d5, d6, va, vb, vc, v, w, denom

      ab(:) = b(:) - a(:)
      ac(:) = c(:) - a(:)
      ap(:) = p(:) - a(:)
      d1 = dot_product(ab, ap)
      d2 = dot_product(ac, ap)
      if ((d1 <= 0.0_DP) .and. (d2 <= 0.0_DP)) then
         q(:) = a(:)
         feat = 4
         return
      end if
      bp(:) = p(:) - b(:)
      d3 = dot_product(ab, bp)
      d4 = dot_product(ac, bp)
      if ((d3 >= 0.0_DP) .and. (d4 <= d3)) then
         q(:) = b(:)
         feat = 5
         return
      end if
      vc = d1 * d4 - d3 * d2
      if ((vc <= 0.0_DP) .and. (d1 >= 0.0_DP) .and. (d3 <= 0.0_DP)) then
         v = d1 / (d1 - d3)
         q(:) = a(:) + v * ab(:)
         feat = 1
         return
      end if
      cp(:) = p(:) - c(:)
      d5 = dot_product(ab, cp)
      d6 = dot_product(ac, cp)
      if ((d6 >= 0.0_DP) .and. (d5 <= d6)) then
         q(:) = c(:)
         feat = 6
         return
      end if
      vb = d5 * d2 - d1 * d6
      if ((vb <= 0.0_DP) .and. (d2 >= 0.0_DP) .and. (d6 <= 0.0_DP)) then
         w = d2 / (d2 - d6)
         q(:) = a(:) + w * ac(:)
         feat = 3
         return
      end if
      va = d3 * d6 - d5 * d4
      if ((va <= 0.0_DP) .and. ((d4 - d3) >= 0.0_DP) .and. ((d5 - d6) >= 0.0_DP)) then
         w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
         q(:) = b(:) + w * (c(:) - b(:))
         feat = 2
         return
      end if
      denom = 1.0_DP / (va + vb + vc)
      v = vb * denom
      w = vc * denom
      q(:) = a(:) + ab(:) * v + ac(:) * w
      feat = 0

      return
   end subroutine closest_on_triangle


   module logical function body_shape_mesh_shadowed(self, i, x, sun)
      class(body_shape_mesh), intent(in) :: self
      integer(I4B), intent(in) :: i
      real(DP), intent(in) :: x(3), sun(3)
      real(DP) :: t
      integer(I4B) :: hit
      call segment_bvh(self, x, 3 * self%r_out * sun, .true., t, hit, i)
      body_shape_mesh_shadowed = hit > 0
   end function body_shape_mesh_shadowed


   module subroutine body_shape_mesh_first_hit(self, i, x, dir, hit, dist)
      !! author: David A. Minton
      !!
      !! The segment reaches 3 r_out, past anything on the mesh from a start within r_out of the origin
      implicit none
      ! Arguments
      class(body_shape_mesh),    intent(in)  :: self
      integer(I4B),              intent(in)  :: i
      real(DP), dimension(NDIM), intent(in)  :: x
      real(DP), dimension(NDIM), intent(in)  :: dir
      integer(I4B),              intent(out) :: hit
      real(DP),                  intent(out) :: dist

      call segment_bvh(self, x, 3 * self%r_out * dir, .false., dist, hit, i)
      dist = 3 * self%r_out * dist

      return
   end subroutine body_shape_mesh_first_hit


   subroutine segment_bvh(mesh, p0, d, lany, tbest, ibest, ignore)
      !! First crossing of the segment p0 + t d, 0 <= t <= 1, with a face (Moller and Trumbore 1997), through the hierarchy,
      !! or any crossing at all
      implicit none
      type(body_shape_mesh),     intent(in)  :: mesh  !! The mesh
      real(DP), dimension(NDIM), intent(in)  :: p0    !! Start
      real(DP), dimension(NDIM), intent(in)  :: d     !! Step
      logical,                   intent(in)  :: lany  !! Any crossing will do
      real(DP),                  intent(out) :: tbest !! Fraction of the step at the crossing
      integer(I4B), optional,    intent(in) :: ignore
      integer(I4B),              intent(out) :: ibest !! Index in the hierarchy's order of the face crossed (0: none)
      ! Internals
      integer(I4B), dimension(STACK_SIZE) :: stack
      integer(I4B)                        :: nstack, node, i, c1
      real(DP)                            :: tt, t1, t2
      real(DP), dimension(STACK_SIZE)     :: tstack
      real(DP), dimension(NDIM)           :: rd

      tbest = 1.0_DP
      ibest = 0
      where (abs(d(:)) > TINY_STEP)
         rd(:) = 1.0_DP / d(:)
      elsewhere
         rd(:) = 1.0_DP / TINY_STEP
      end where
      nstack = 1
      stack(1) = 1
      tstack(1) = segment_enters_box(mesh%nbox(:, 1), p0, rd)
      do while (nstack > 0)
         node = stack(nstack)
         nstack = nstack - 1
         if (tstack(nstack + 1) > tbest) cycle
         if (mesh%nchild(node) == 0) then
            do i = mesh%nfirst(node), mesh%nfirst(node) + mesh%ncount(node) - 1
               if (present(ignore)) then
                  if (i == ignore) cycle
               end if
               if (.not. segment_crosses_triangle(mesh%tri(:, i), p0, d, tt)) cycle
               if (tt <= tbest) then
                  tbest = tt
                  ibest = i
               end if
            end do
            if (lany .and. (ibest > 0)) return
         else
            ! The child that the segment enters first goes on top, so that a crossing found there rules out much of the other
            c1 = mesh%nchild(node)
            t1 = segment_enters_box(mesh%nbox(:, c1), p0, rd)
            t2 = segment_enters_box(mesh%nbox(:, c1 + 1), p0, rd)
            if (t1 <= t2) then
               call push(c1 + 1, t2)
               call push(c1, t1)
            else
               call push(c1, t1)
               call push(c1 + 1, t2)
            end if
         end if
      end do

      return

   contains

      subroutine push(child, t)
         !! Puts a node on the stack if the segment enters it before the nearest crossing so far
         implicit none
         integer(I4B), intent(in) :: child !! The node
         real(DP),     intent(in) :: t     !! Fraction of the step at which the segment enters it

         if (t > tbest) return
         nstack = nstack + 1
         stack(nstack) = child
         tstack(nstack) = t

         return
      end subroutine push

   end subroutine segment_bvh


   pure function segment_enters_box(box, p0, rd) result(t)
      !! Fraction of the step at which the segment p0 + t d, 0 <= t <= 1, enters the box, or 2 if it does not meet it. The
      !! box is taken a few roundings larger than it is, so that no face on its border is missed.
      implicit none
      real(DP), dimension(6),    intent(in) :: box !! Low corner, high corner
      real(DP), dimension(NDIM), intent(in) :: p0  !! Start
      real(DP), dimension(NDIM), intent(in) :: rd  !! One over each component of the step
      real(DP)                              :: t   !! Fraction of the step
      real(DP) :: a1, a2, a3, b1, b2, b3, t1

      a1 = (box(1) - p0(1)) * rd(1)
      b1 = (box(4) - p0(1)) * rd(1)
      a2 = (box(2) - p0(2)) * rd(2)
      b2 = (box(5) - p0(2)) * rd(2)
      a3 = (box(3) - p0(3)) * rd(3)
      b3 = (box(6) - p0(3)) * rd(3)
      t = max(0.0_DP, min(a1, b1), min(a2, b2), min(a3, b3)) * (1.0_DP - BOX_MARGIN)
      t1 = min(1.0_DP, max(a1, b1), max(a2, b2), max(a3, b3)) * (1.0_DP + BOX_MARGIN)
      if (t > t1) t = 2.0_DP

      return
   end function segment_enters_box


   function ray_crossings(mesh, x) result(ncross)
      !! Number of faces crossed by the segment from x along RAY_DIR to beyond the sphere r_out
      implicit none
      type(body_shape_mesh),     intent(in) :: mesh   !! The mesh
      real(DP), dimension(NDIM), intent(in) :: x      !! Start of the ray
      integer(I4B)                          :: ncross !! Faces crossed
      ! Internals
      integer(I4B), dimension(STACK_SIZE) :: stack
      integer(I4B)                        :: nstack, node, i, c1
      real(DP), dimension(NDIM)           :: d
      real(DP)                            :: tt

      d(:) = RAY_DIR(:) * (norm2(x) + 2 * mesh%r_out)
      ncross = 0
      nstack = 1
      stack(1) = 1
      do while (nstack > 0)
         node = stack(nstack)
         nstack = nstack - 1
         if (.not. segment_meets_box(mesh%nbox(:, node), x, d, 1.0_DP)) cycle
         if (mesh%nchild(node) == 0) then
            do i = mesh%nfirst(node), mesh%nfirst(node) + mesh%ncount(node) - 1
               if (segment_crosses_triangle(mesh%tri(:, i), x, d, tt)) ncross = ncross + 1
            end do
         else
            c1 = mesh%nchild(node)
            nstack = nstack + 2
            stack(nstack - 1) = c1 + 1
            stack(nstack) = c1
         end if
      end do

      return
   end function ray_crossings


   module function segment_crosses_triangle(tri, p0, d, tt) result(lcross)
      !! Whether the segment p0 + t d, 0 <= t <= 1, crosses a triangle (Moller and Trumbore 1997), and where
      implicit none
      real(DP), dimension(9),    intent(in)  :: tri    !! The triangle's three vertices
      real(DP), dimension(NDIM), intent(in)  :: p0     !! Start
      real(DP), dimension(NDIM), intent(in)  :: d      !! Step
      real(DP),                  intent(out) :: tt     !! Fraction of the step at the crossing
      logical                                :: lcross !! Whether it crosses
      real(DP), dimension(NDIM) :: e1, e2, pv, tv, qv
      real(DP)                  :: det, inv, u, v

      lcross = .false.
      tt = 1.0_DP
      e1(:) = tri(4:6) - tri(1:3)
      e2(:) = tri(7:9) - tri(1:3)
      pv(:) = cross(d, e2)
      det = dot_product(e1, pv)
      if (abs(det) <= tiny(1.0_DP)) return
      inv = 1.0_DP / det
      tv(:) = p0(:) - tri(1:3)
      u = dot_product(tv, pv) * inv
      if ((u < 0.0_DP) .or. (u > 1.0_DP)) return
      qv(:) = cross(tv, e1)
      v = dot_product(d, qv) * inv
      if ((v < 0.0_DP) .or. (u + v > 1.0_DP)) return
      tt = dot_product(e2, qv) * inv
      lcross = (tt >= 0.0_DP) .and. (tt <= 1.0_DP)

      return
   end function segment_crosses_triangle


   pure function segment_meets_box(box, p0, d, tmax) result(lmeet)
      !! Slab test: whether p0 + t d, 0 <= t <= tmax, meets the box
      implicit none
      real(DP), dimension(6),    intent(in) :: box   !! Low corner, high corner
      real(DP), dimension(NDIM), intent(in) :: p0    !! Start
      real(DP), dimension(NDIM), intent(in) :: d     !! Step
      real(DP),                  intent(in) :: tmax  !! Largest t of interest
      logical                               :: lmeet !! Whether it meets the box
      real(DP)     :: t0, t1, ta, tb
      integer(I4B) :: k

      t0 = 0.0_DP
      t1 = tmax
      lmeet = .false.
      do k = 1, NDIM
         if (d(k) == 0.0_DP) then
            if ((p0(k) < box(k)) .or. (p0(k) > box(k + 3))) return
         else
            ta = (box(k) - p0(k)) / d(k)
            tb = (box(k + 3) - p0(k)) / d(k)
            t0 = max(t0, min(ta, tb))
            t1 = min(t1, max(ta, tb))
            if (t0 > t1) return
         end if
      end do
      lmeet = .true.

      return
   end function segment_meets_box


   subroutine select_nth(idx, key, n)
      !! Reorders idx so that key(idx(n)) is the n-th smallest, with no larger key before it and no smaller after
      implicit none
      integer(I4B), dimension(:), intent(inout) :: idx !! Indices into key
      real(DP),     dimension(:), intent(in)    :: key !! Sort keys
      integer(I4B),               intent(in)    :: n   !! Rank wanted
      integer(I4B) :: lo, hi, i, j, tmp
      real(DP)     :: pivot

      lo = 1
      hi = size(idx)
      do while (hi > lo)
         pivot = key(idx((lo + hi) / 2))
         i = lo
         j = hi
         do while (i <= j)
            do while (key(idx(i)) < pivot)
               i = i + 1
            end do
            do while (key(idx(j)) > pivot)
               j = j - 1
            end do
            if (i <= j) then
               tmp = idx(i)
               idx(i) = idx(j)
               idx(j) = tmp
               i = i + 1
               j = j - 1
            end if
         end do
         if (n <= j) then
            hi = j
         else if (n >= i) then
            lo = i
         else
            exit
         end if
      end do

      return
   end subroutine select_nth


   module subroutine body_shape_sort_index(key, order)
      !! The order that sorts the keys (heap sort, which needs no work space)
      implicit none
      integer(I8B), dimension(:), intent(in)  :: key   !! The keys
      integer(I4B), dimension(:), intent(out) :: order !! Indices of the keys in increasing order
      integer(I4B) :: n, i, last, tmp

      n = size(key)
      do i = 1, n
         order(i) = i
      end do
      do i = n / 2, 1, -1
         call sift(i, n)
      end do
      do last = n, 2, -1
         tmp = order(1)
         order(1) = order(last)
         order(last) = tmp
         call sift(1, last - 1)
      end do

      return

   contains

      subroutine sift(start, nlast)
         !! Move order(start) down the heap order(1:nlast)
         implicit none
         integer(I4B), intent(in) :: start !! Node to move
         integer(I4B), intent(in) :: nlast !! Size of the heap
         integer(I4B) :: root, child, t

         root = start
         do while (2 * root <= nlast)
            child = 2 * root
            if (child < nlast) then
               if (key(order(child)) < key(order(child + 1))) child = child + 1
            end if
            if (key(order(root)) < key(order(child))) then
               t = order(root)
               order(root) = order(child)
               order(child) = t
               root = child
            else
               return
            end if
         end do

         return
      end subroutine sift

   end subroutine body_shape_sort_index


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

end submodule s_body_shape_mesh

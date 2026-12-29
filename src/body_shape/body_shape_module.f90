! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module body_shape
   !! author: David A. Minton
   !!
   !! Shapes of bodies for collision detection, ellipsoids and closed triangle meshes, and the gravity of a uniform body
   !! of a mesh's shape, in the body's own frame with the body's centre at the origin.
   !!
   !! Every shape answers the same queries: its signed distance $s$ (negative inside), cheap bounds on it, and whether a
   !! sphere moving along a segment or along a curved path touches it, and where first. The signed distance is
   !! 1-Lipschitz, so for a segment from $p_0$ to $p_1$ of length $L$ every point of the segment is at least
   !! $\frac{1}{2}(s(p_0) + s(p_1) - L)$ from the surface, and lower bounds at its two ends rule out contact for nearly
   !! every step without the exact distance. A curved path is tested piece by piece against its chords
   !! (body_shape_path_hit).
   use globals
   implicit none
   private

   public :: body_shape_geometry, body_shape_ellipsoid, body_shape_mesh, body_shape_path, body_shape_field, &
             body_shape_exchange, body_shape_beam

   type, abstract :: body_shape_path
      !! A path through a step, which a shape is tested against (body_shape_path_hit). An extension holds what the path
      !! needs, so the test needs no procedure argument and no global state.
   contains
      procedure(path_at), deferred :: at
         !! The position, in the body's frame, at a fraction of the step
   end type body_shape_path

   abstract interface
      function path_at(self, t) result(x)
         !! The position, in the body's frame, at fraction t of the step
         import :: body_shape_path, DP, NDIM
         implicit none
         class(body_shape_path), intent(in) :: self !! The path
         real(DP),               intent(in) :: t    !! Fraction of the step, 0 to 1
         real(DP), dimension(NDIM)          :: x    !! Position
      end function path_at
   end interface

   type, abstract :: body_shape_geometry
      !! A shape about the origin of the body's frame
      real(DP) :: r_out = 0.0_DP
         !! Radius of the sphere about the origin that holds the shape
      real(DP) :: r_in = 0.0_DP
         !! Radius of the sphere about the origin that the shape holds
   contains
      procedure(geometry_distance), deferred :: distance
         !! Exact signed distance of a point from the surface, negative inside
      procedure(geometry_bounds),   deferred :: bounds
         !! Lower and upper bounds on the signed distance, cheaper than the distance
      procedure(geometry_segment),  deferred :: segment_hit
         !! Whether a sphere moving along a segment touches the shape, and where first
      procedure :: path_hit => body_shape_path_hit
         !! Whether a sphere moving along a curved path touches the shape, and where first
      procedure :: inside   => body_shape_inside
         !! Whether a point is inside the shape
   end type body_shape_geometry

   type, extends(body_shape_geometry) :: body_shape_ellipsoid
      !! A triaxial ellipsoid
      real(DP), dimension(NDIM)       :: semi = 0.0_DP
         !! Semi-axes, along the columns of `axes`
      real(DP), dimension(NDIM, NDIM) :: axes = reshape([1.0_DP, 0.0_DP, 0.0_DP, 0.0_DP, 1.0_DP, 0.0_DP, 0.0_DP, &
                                                         0.0_DP, 1.0_DP], [NDIM, NDIM])
         !! Rotation matrix whose columns are the ellipsoid's axes in the body's frame
   contains
      procedure :: setup       => body_shape_ellipsoid_setup
      procedure :: distance    => body_shape_ellipsoid_distance
      procedure :: bounds      => body_shape_ellipsoid_bounds
      procedure :: segment_hit => body_shape_ellipsoid_segment_hit
   end type body_shape_ellipsoid

   type, extends(body_shape_geometry) :: body_shape_mesh
      !! A closed, outward-wound triangle mesh, with a bounding volume hierarchy over its faces and a grid of samples of
      !! its signed distance
      integer(I4B) :: nface = 0
         !! Number of faces
      integer(I4B) :: nnode = 0
         !! Number of nodes of the hierarchy
      integer(I4B) :: nfold = 0
         !! Number of folded edges (whose two faces turn back over each other)
      real(DP),     dimension(:,:), allocatable :: nbox
         !! Bounding box of each node: low corner, high corner (6, nnode)
      integer(I4B), dimension(:),   allocatable :: nchild
         !! First of the two children of each node, 0 for a leaf
      integer(I4B), dimension(:),   allocatable :: nfirst
         !! First face of a leaf, in the hierarchy's order
      integer(I4B), dimension(:),   allocatable :: ncount
         !! Number of faces of a leaf
      integer(I4B), dimension(:),   allocatable :: fid
         !! Index in the input of each face, in the hierarchy's order
      real(DP),     dimension(:,:), allocatable :: tri
         !! The three vertices of each face, in the hierarchy's order (9, nface)
      real(DP),     dimension(:,:), allocatable :: pnorm
         !! Pseudonormals of each face: of the face, of its three sides and of its three vertices (21, nface)
      logical,      dimension(:),   allocatable :: suspect
         !! Faces next to a fold, whose pseudonormals cannot give the sign of the distance
      integer(I4B), dimension(NDIM)             :: ngrid = 0
         !! Number of samples of the distance along each axis (0: no grid)
      real(DP),     dimension(NDIM)             :: gmin = 0.0_DP
         !! Position of the first sample
      real(DP)                                  :: gh = 0.0_DP
         !! Spacing of the samples
      real(DP)                                  :: gerr = 0.0_DP
         !! Largest error of the interpolated distance, $\frac{\sqrt 3}{2}$ gh
      real(DP),     dimension(:,:,:), allocatable :: sdf
         !! Samples of the signed distance
   contains
      procedure :: setup       => body_shape_mesh_setup
      procedure :: distance    => body_shape_mesh_distance
      procedure :: bounds      => body_shape_mesh_bounds
      procedure :: shadowed => body_shape_mesh_shadowed
      procedure :: first_hit   => body_shape_mesh_first_hit
      procedure :: segment_hit => body_shape_mesh_segment_hit
   end type body_shape_mesh

   type :: body_shape_exchange
      !! Radiative exchange between the faces of a mesh, each a diffuse (Lambertian) emitter. Constant for a rigid body.
      !! Faces are in the order of the mesh's hierarchy. The view factor $F_{ij}$ is the fraction of the light leaving
      !! face i that lands on face j. $S_{ij} = A_i F_{ij}$ is symmetric to rounding (reciprocity) and no row of F sums to
      !! more than one, so that an exchange creates no energy.
      integer(I4B) :: nface = 0
         !! Number of faces (0: not set up)
      integer(I4B) :: nray = 0
         !! Rays traced from each face
      integer(I8B), dimension(:),   allocatable :: first
         !! First entry of each face's row of F in col and view (nface + 1)
      integer(I4B), dimension(:),   allocatable :: col
         !! Face that receives
      real(DP),     dimension(:),   allocatable :: view
         !! View factor $F_{ij}$
      real(DP),     dimension(:),   allocatable :: area
         !! Area of each face
      real(DP),     dimension(:),   allocatable :: sky
         !! Fraction of the light leaving each face that escapes to space, $1 - \sum_j F_{ij}$
      real(DP),     dimension(:,:), allocatable :: recoil
         !! Net force (1:3) and torque about the origin (4:6) on the body per unit area and unit emitted flux over c, for
         !! light that leaves each face once: the photons that land on another face return the momentum they took
      real(DP),     dimension(:,:), allocatable :: recoil_all
         !! The same when every face re-emits all that lands on it, summed over every bounce: per unit area and unit flux
         !! first absorbed
      real(DP),     dimension(:),   allocatable :: work
         !! Work array of the solution for the bounces (nface)
   contains
      procedure :: setup    => body_shape_exchange_setup
      procedure :: bounce   => body_shape_exchange_bounce
      procedure :: solve    => body_shape_exchange_solve
   end type body_shape_exchange

   type :: body_shape_beam
      !! The faces of a mesh in a parallel beam of light: how each is turned toward it, and which are in the shadow of
      !! others. It depends only on the mesh and the direction of the beam in the body's frame, so it is kept until the beam
      !! is aimed in another direction. Faces are in the order of the mesh's hierarchy.
      logical                                   :: lset = .false.
         !! The beam has been aimed
      logical                                   :: lshadow = .false.
         !! The faces shadow each other
      real(DP), dimension(NDIM)                 :: dir = 0.0_DP
         !! Unit vector toward the source
      real(DP), dimension(:), allocatable       :: cosine
         !! Flux landing on each face per unit flux of the beam: the cosine of the angle of incidence, 0 for a face that is
         !! turned away or in shadow (nface)
      real(DP), dimension(NDIM)                 :: force  = 0.0_DP
         !! Force of the light landing on the body, per unit of the beam's flux over c
      real(DP), dimension(NDIM)                 :: torque = 0.0_DP
         !! Its torque about the origin
      ! Work arrays: the faces sorted into the cells of a square grid across the beam
      integer(I4B), dimension(:,:), allocatable :: span
         !! First and last cell of each face along both axes of the grid (4, nface)
      integer(I4B), dimension(:),   allocatable :: first
         !! First entry of each cell in list
      integer(I4B), dimension(:),   allocatable :: list
         !! The faces that each cell may hold a part of
      real(DP),     dimension(:,:), allocatable :: box
         !! Bounds of each face across the beam, low and high along both axes, and the highest along it (5, nface)
   contains
      procedure :: aim => body_shape_beam_aim
   end type body_shape_beam

   type :: body_shape_field
      !! The gravity of a uniform body bounded by a closed, outward-wound triangle mesh, in closed form, valid outside, on
      !! and inside it (Werner and Scheeres 1997): one logarithm per edge and one arctangent per face
      integer(I4B) :: nvert = 0
         !! Number of vertices
      integer(I4B) :: nface = 0
         !! Number of faces
      integer(I4B) :: nedge = 0
         !! Number of edges, each shared by two faces
      real(DP),     dimension(:,:), allocatable :: vert
         !! Vertex positions in the body's frame (NDIM, nvert)
      integer(I4B), dimension(:,:), allocatable :: face
         !! Vertices of each face, counted from 1 (3, nface)
      integer(I4B), dimension(:,:), allocatable :: edge
         !! Vertices of each edge (2, nedge)
      real(DP),     dimension(:,:), allocatable :: fdyad
         !! Face dyad $\hat n_f \hat n_f^T$ of each face (6, nface), in the order xx, yy, zz, xy, yz, zx
      real(DP),     dimension(:,:), allocatable :: edyad
         !! Edge dyad $\hat n_A \hat n^A_e{}^T + \hat n_B \hat n^B_e{}^T$ of each edge (6, nedge), same order
      real(DP),     dimension(:),   allocatable :: elen
         !! Length of each edge (nedge)
      real(DP) :: volume = 0.0_DP
         !! Volume enclosed
      real(DP), dimension(NDIM, NDIM) :: second_moment = 0.0_DP
         !! Second moments of the volume about the origin, $\int x_i x_j \, dV$
      real(DP) :: r_out = 0.0_DP
         !! Radius of the sphere about the origin that holds the mesh
   contains
      procedure :: setup  => body_shape_field_setup
      procedure :: points => body_shape_field_points
   end type body_shape_field

   abstract interface
      function geometry_distance(self, x) result(s)
         import :: body_shape_geometry, DP, NDIM
         implicit none
         class(body_shape_geometry), intent(in) :: self !! The shape
         real(DP), dimension(NDIM),  intent(in) :: x    !! A point in the body's frame
         real(DP)                               :: s    !! Signed distance, negative inside
      end function geometry_distance

      subroutine geometry_bounds(self, x, slo, shi)
         import :: body_shape_geometry, DP, NDIM
         implicit none
         class(body_shape_geometry), intent(in)  :: self !! The shape
         real(DP), dimension(NDIM),  intent(in)  :: x    !! A point in the body's frame
         real(DP),                   intent(out) :: slo  !! Lower bound on the signed distance
         real(DP),                   intent(out) :: shi  !! Upper bound on the signed distance
      end subroutine geometry_bounds

      function geometry_segment(self, p0, p1, radius, t, dev) result(lhit)
         import :: body_shape_geometry, DP, NDIM
         implicit none
         class(body_shape_geometry), intent(in)           :: self   !! The shape
         real(DP), dimension(NDIM),  intent(in)           :: p0     !! Start of the segment
         real(DP), dimension(NDIM),  intent(in)           :: p1     !! End of the segment
         real(DP),                   intent(in)           :: radius !! Radius of the moving sphere (0 for a point)
         real(DP),                   intent(out)          :: t      !! Fraction of the segment at first contact
         real(DP),                   intent(in), optional :: dev    !! Grow the sphere by this much
         logical                                          :: lhit   !! Contact along the segment
      end function geometry_segment
   end interface

   interface
      module function body_shape_path_hit(self, path, radius, dev, t, tol, nchord) result(lhit)
         !! Whether a sphere of `radius` moving along a curved path touches the shape, and where first. `path%at(t)` is the
         !! position in the body's frame at fraction t of the step, and `dev` bounds how far the path strays from the
         !! chord p(0) to p(1): dev = max |d^2 p / dt^2| / 8.
         implicit none
         class(body_shape_geometry), intent(in)            :: self   !! The shape
         class(body_shape_path),     intent(in)            :: path   !! The path, in the body's frame
         real(DP),                   intent(in)            :: radius !! Radius of the moving sphere (0 for a point)
         real(DP),                   intent(in)            :: dev    !! Largest distance of the path from its chord
         real(DP),                   intent(out)           :: t      !! Fraction of the step at first contact
         real(DP),                   intent(in),  optional :: tol    !! Tolerance on the place of contact
         integer(I4B),               intent(out), optional :: nchord !! Number of chords that needed an exact test
         logical                                           :: lhit   !! Contact during the step
      end function body_shape_path_hit

      module function body_shape_inside(self, x) result(linside)
         !! Whether a point is inside the shape: its bounds decide all but the points near the surface
         implicit none
         class(body_shape_geometry), intent(in) :: self    !! The shape
         real(DP), dimension(NDIM),  intent(in) :: x       !! A point in the body's frame
         logical                                :: linside !! Inside
      end function body_shape_inside

      module subroutine body_shape_ellipsoid_setup(self, semi, axes)
         !! Sets an ellipsoid from its semi-axes and their directions
         implicit none
         class(body_shape_ellipsoid),     intent(inout)        :: self !! The ellipsoid
         real(DP), dimension(NDIM),       intent(in)           :: semi !! Semi-axes
         real(DP), dimension(NDIM, NDIM), intent(in), optional :: axes !! Their directions, as the columns of a rotation
                                                                       !! matrix (default: the body's axes)
      end subroutine body_shape_ellipsoid_setup

      module function body_shape_ellipsoid_distance(self, x) result(s)
         implicit none
         class(body_shape_ellipsoid), intent(in) :: self
         real(DP), dimension(NDIM),   intent(in) :: x
         real(DP)                                :: s
      end function body_shape_ellipsoid_distance

      module subroutine body_shape_ellipsoid_bounds(self, x, slo, shi)
         implicit none
         class(body_shape_ellipsoid), intent(in)  :: self
         real(DP), dimension(NDIM),   intent(in)  :: x
         real(DP),                    intent(out) :: slo
         real(DP),                    intent(out) :: shi
      end subroutine body_shape_ellipsoid_bounds

      module function body_shape_ellipsoid_segment_hit(self, p0, p1, radius, t, dev) result(lhit)
         implicit none
         class(body_shape_ellipsoid), intent(in)           :: self
         real(DP), dimension(NDIM),   intent(in)           :: p0
         real(DP), dimension(NDIM),   intent(in)           :: p1
         real(DP),                    intent(in)           :: radius
         real(DP),                    intent(out)          :: t
         real(DP),                    intent(in), optional :: dev
         logical                                           :: lhit
      end function body_shape_ellipsoid_segment_hit

      module subroutine body_shape_mesh_setup(self, vert, face, ncell, ierr, errmsg)
         !! Builds a mesh's hierarchy, pseudonormals and distance grid from its vertices and faces
         implicit none
         class(body_shape_mesh),       intent(inout) :: self   !! The mesh
         real(DP),     dimension(:,:), intent(in)    :: vert   !! Vertex positions in the body's frame (NDIM, nvert)
         integer(I4B), dimension(:,:), intent(in)    :: face   !! Vertices of each face, counted from 1, wound
                                                               !! counter-clockwise seen from outside (3, nface)
         integer(I4B),                 intent(in)    :: ncell  !! Cells of the distance grid along the mesh's longest
                                                               !! extent (0: no grid)
         integer(I4B),                 intent(out)   :: ierr   !! 0 on success
         character(len=*),             intent(out)   :: errmsg !! What went wrong
      end subroutine body_shape_mesh_setup

      module function body_shape_mesh_distance(self, x) result(s)
         implicit none
         class(body_shape_mesh),    intent(in) :: self
         real(DP), dimension(NDIM), intent(in) :: x
         real(DP)                              :: s
      end function body_shape_mesh_distance

      module subroutine body_shape_mesh_bounds(self, x, slo, shi)
         implicit none
         class(body_shape_mesh),    intent(in)  :: self
         real(DP), dimension(NDIM), intent(in)  :: x
         real(DP),                  intent(out) :: slo
         real(DP),                  intent(out) :: shi
      end subroutine body_shape_mesh_bounds

      module logical function body_shape_mesh_shadowed(self, i, x, sun)
         class(body_shape_mesh), intent(in) :: self
         integer(I4B), intent(in) :: i
         real(DP), intent(in) :: x(3), sun(3)
      end function body_shape_mesh_shadowed

      module subroutine body_shape_mesh_first_hit(self, i, x, dir, hit, dist)
         !! First face that a ray from the surface meets
         implicit none
         class(body_shape_mesh),    intent(in)  :: self !! The mesh
         integer(I4B),              intent(in)  :: i    !! Face the ray leaves, which it cannot meet (0: none)
         real(DP), dimension(NDIM), intent(in)  :: x    !! Start of the ray, within r_out of the origin
         real(DP), dimension(NDIM), intent(in)  :: dir  !! Unit direction of the ray
         integer(I4B),              intent(out) :: hit  !! Face met, in the hierarchy's order (0: none)
         real(DP),                  intent(out) :: dist !! Distance to it
      end subroutine body_shape_mesh_first_hit

      module subroutine body_shape_exchange_setup(self, mesh, nray)
         !! Traces the rays of every face and assembles the view factors and recoils
         implicit none
         class(body_shape_exchange), intent(inout) :: self !! The exchange
         type(body_shape_mesh),      intent(in)    :: mesh !! The mesh, set up
         integer(I4B),               intent(in)    :: nray !! Rays traced from each face
      end subroutine body_shape_exchange_setup

      module function segment_crosses_triangle(tri, p0, d, tt) result(lcross)
         !! Whether the segment p0 + t d, 0 <= t <= 1, crosses a triangle (Moller and Trumbore 1997), and where
         implicit none
         real(DP), dimension(9),    intent(in)  :: tri    !! The triangle's three vertices
         real(DP), dimension(NDIM), intent(in)  :: p0     !! Start
         real(DP), dimension(NDIM), intent(in)  :: d      !! Step
         real(DP),                  intent(out) :: tt     !! Fraction of the step at the crossing
         logical                                :: lcross !! Whether it crosses
      end function segment_crosses_triangle

      module subroutine body_shape_beam_aim(self, mesh, area, dir, lshadow)
         !! Finds the light on each face, unless the beam already has this direction
         implicit none
         class(body_shape_beam),    intent(inout) :: self    !! The beam
         type(body_shape_mesh),     intent(in)    :: mesh    !! The mesh, set up. Always the same one for a beam
         real(DP), dimension(:),    intent(in)    :: area    !! Area of each face
         real(DP), dimension(NDIM), intent(in)    :: dir     !! Unit vector toward the source in the body's frame
         logical,                   intent(in)    :: lshadow !! The faces shadow each other
      end subroutine body_shape_beam_aim

      module subroutine body_shape_exchange_bounce(self, source, reflectivity, radiosity, total, change, largest)
         !! One bounce: the flux landing on each face, from outside and from the others, $s_i + \rho \sum_j F_{ij} B_j$
         implicit none
         class(body_shape_exchange), intent(in)    :: self         !! The exchange
         real(DP), dimension(:),     intent(in)    :: source       !! Flux from outside, $s$
         real(DP),                   intent(in)    :: reflectivity !! Factor of the flux from the others, $\rho$
         real(DP), dimension(:),     intent(in)    :: radiosity    !! Flux leaving each face, $B$
         real(DP), dimension(:),     intent(inout) :: total        !! Flux landing on each face: its last value, then the new
         real(DP),                   intent(out)   :: change       !! Largest change of total
         real(DP),                   intent(out)   :: largest      !! Largest value of total
      end subroutine body_shape_exchange_bounce

      module subroutine body_shape_exchange_solve(self, source, reflectivity, total, lguess)
         !! Total flux landing on each face with every bounce, $x = s + \rho F x$
         implicit none
         class(body_shape_exchange), intent(inout) :: self         !! The exchange
         real(DP), dimension(:),     intent(in)    :: source       !! Flux from outside, $s$
         real(DP),                   intent(in)    :: reflectivity !! Fraction of what lands that leaves again, $\rho$
         real(DP), dimension(:),     intent(inout) :: total        !! Total flux, $x$
         logical, optional,          intent(in)    :: lguess       !! Start from the values in total (default: from $s$)
      end subroutine body_shape_exchange_solve

      module function body_shape_mesh_segment_hit(self, p0, p1, radius, t, dev) result(lhit)
         implicit none
         class(body_shape_mesh),    intent(in)           :: self
         real(DP), dimension(NDIM), intent(in)           :: p0
         real(DP), dimension(NDIM), intent(in)           :: p1
         real(DP),                  intent(in)           :: radius
         real(DP),                  intent(out)          :: t
         real(DP),                  intent(in), optional :: dev
         logical                                         :: lhit
      end function body_shape_mesh_segment_hit

      module subroutine body_shape_field_setup(self, vert, face, ierr, errmsg)
         !! Finds a mesh's edges and the dyads, edge lengths, volume and outer radius its field needs
         implicit none
         class(body_shape_field),      intent(inout) :: self   !! The field
         real(DP),     dimension(:,:), intent(in)    :: vert   !! Vertex positions in the body's frame (NDIM, nvert)
         integer(I4B), dimension(:,:), intent(in)    :: face   !! Vertices of each face, counted from 1, wound
                                                               !! counter-clockwise seen from outside (3, nface)
         integer(I4B),                 intent(out)   :: ierr   !! 0 on success
         character(len=*),             intent(out)   :: errmsg !! What went wrong
      end subroutine body_shape_field_setup

      module subroutine body_shape_field_points(self, grho, x, acc, pot)
         !! The acceleration and potential of the field at a set of points, NLANE at a time, the batches spread over the
         !! threads unless called from within a parallel region
         implicit none
         class(body_shape_field),  intent(in)  :: self !! The field
         real(DP),                 intent(in)  :: grho !! $G \rho$
         real(DP), dimension(:,:), intent(in)  :: x    !! Points in the body's frame (NDIM, n)
         real(DP), dimension(:,:), intent(out) :: acc  !! Accelerations $\nabla U$ (NDIM, n)
         real(DP), dimension(:),   intent(out) :: pot  !! Potentials $U > 0$ (n)
      end subroutine body_shape_field_points

      module subroutine body_shape_sort_index(key, order)
         !! The order that sorts the keys
         implicit none
         integer(I8B), dimension(:), intent(in)  :: key   !! The keys
         integer(I4B), dimension(:), intent(out) :: order !! Indices of the keys in increasing order
      end subroutine body_shape_sort_index
   end interface

end module body_shape

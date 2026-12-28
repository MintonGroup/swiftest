! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (swiftest) s_swiftest_shape
   !! author: David A. Minton
   !!
   !! Shapes of bodies in collision detection (COLLISION_GEOMETRY). A body's shape, an ellipsoid or a closed triangle mesh,
   !! lives in its body frame, the frame of its attitude, with its centre of mass at the origin. When the collision
   !! geometry asks for it, a pair in which one body has a shape is tested by sweeping the other, as a sphere of its radius,
   !! along their relative two-body path over the step, seen from the shaped body as it turns (swiftest_shape_pair_hit).
   !! When both have one, the larger shape is tested against the smaller body's sphere.
   !!
   !! The shapes are read from three streams of the dataset: shapes.arrows, one row per body (its id, the semi-axes a, b, c
   !! of its ellipsoid or NaN, the quaternion q0..q3 of the ellipsoid's axes in the body frame, and the numbers of vertices
   !! and faces of its mesh, 0 for none), shape_vertices.arrows (id, x, y, z in DU, in the body frame) and
   !! shape_faces.arrows (id, v1, v2, v3, counted from 0, wound counter-clockwise seen from outside). The vertices and faces
   !! of each body are in order and in the order of shapes.arrows.
   use arrow_io
   use shgrav, only : shgrav_body_frame, shgrav_acc_points
   use, intrinsic :: iso_fortran_env, only : ERROR_UNIT
   use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, IEEE_QUIET_NAN

   integer(I4B), parameter :: MESH_GRID_CELLS = 64
      !! Cells of a mesh's distance grid along its longest extent

   type, extends(body_shape_path) :: shape_kepler_path
      !! The relative two-body path of a pair over a step, seen from the frame of a body that turns at a constant rate
      real(DP)                        :: mu   = 0.0_DP !! G times the mass of the pair
      real(DP)                        :: dt   = 0.0_DP !! Length of the step
      real(DP)                        :: tend = 0.0_DP !! Time at the end of the step
      real(DP)                        :: tatt = 0.0_DP !! Time of the attitude att
      real(DP), dimension(NDIM)       :: x1   = 0.0_DP !! Relative position at the end of the step
      real(DP), dimension(NDIM)       :: v1   = 0.0_DP !! Relative velocity at the end of the step
      real(DP), dimension(NDIM, NDIM) :: att  = 0.0_DP !! Body frame to inertial frame at tatt
      real(DP), dimension(NDIM)       :: w    = 0.0_DP !! Angular velocity of the body (rad / TU), inertial frame
   contains
      procedure :: at => shape_kepler_path_at
   end type shape_kepler_path

contains

   module subroutine swiftest_shape_read(self, dataset_dir, param)
      !! author: David A. Minton
      !!
      !! Reads the shapes of the bodies from a dataset. Leaves the system without any if shapes.arrows does not exist.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self
      character(len=*),             intent(in)    :: dataset_dir
      class(swiftest_parameters),   intent(inout) :: param
      ! Internals
      type(arrow_reader) :: reader
      logical :: lexists
      integer(I8B) :: nbatches, nrows, b, r
      integer(I4B) :: ncols, k, nshape, ntot
      integer(I4B), dimension(:), allocatable :: id_col, nv_col, nf_col, grav_col, i1, i2, i3, cursor
      logical :: lgrav_col
      real(DP), dimension(:), allocatable :: a_col, b_col, c_col, q0, q1, q2, q3
      character(len=:), allocatable :: path

      if (allocated(self%shapes)) deallocate(self%shapes)
      path = trim(dataset_dir) // "/shapes.arrows"
      inquire(file=path, exist=lexists)
      if (.not. lexists) return

      ! One row per body
      call reader%open(path, nbatches, ncols, "swiftest_shape_read shapes")
      allocate(self%shapes(0))
      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "swiftest_shape_read shapes")
         if (nrows <= 0_I8B) cycle
         allocate(id_col(nrows), nv_col(nrows), nf_col(nrows), grav_col(nrows), a_col(nrows), b_col(nrows), c_col(nrows), &
                  q0(nrows), q1(nrows), q2(nrows), q3(nrows))
         call reader%get_col("id",    id_col, "swiftest_shape_read shapes")
         call reader%get_col("a",     a_col,  "swiftest_shape_read shapes")
         call reader%get_col("b",     b_col,  "swiftest_shape_read shapes")
         call reader%get_col("c",     c_col,  "swiftest_shape_read shapes")
         call reader%get_col("q0",    q0,     "swiftest_shape_read shapes")
         call reader%get_col("q1",    q1,     "swiftest_shape_read shapes")
         call reader%get_col("q2",    q2,     "swiftest_shape_read shapes")
         call reader%get_col("q3",    q3,     "swiftest_shape_read shapes")
         call reader%get_col("nvert", nv_col, "swiftest_shape_read shapes")
         call reader%get_col("nface", nf_col, "swiftest_shape_read shapes")
         ! Datasets written before shapes could give gravity have no such column
         lgrav_col = reader%has_col("gravity")
         grav_col(:) = 0
         if (lgrav_col) call reader%get_col("gravity", grav_col, "swiftest_shape_read shapes")
         do r = 1_I8B, nrows
            block
               type(swiftest_shape) :: shp
               shp%id = id_col(r)
               shp%lellipsoid = .not. (ieee_is_nan(a_col(r)) .or. ieee_is_nan(b_col(r)) .or. ieee_is_nan(c_col(r)))
               if (shp%lellipsoid) then
                  shp%semi(:) = [a_col(r), b_col(r), c_col(r)]
                  if (any(shp%semi(:) <= 0.0_DP)) then
                     write(ERROR_UNIT, '(A,I0)') "Error in shapes.arrows: the semi-axes must be positive, body ", shp%id
                     call base_util_exit(FAILURE, param%display_unit)
                  end if
                  shp%ellipsoid_frame(:) = [q0(r), q1(r), q2(r), q3(r)]
                  if (any(ieee_is_nan(shp%ellipsoid_frame(:))) .or. (norm2(shp%ellipsoid_frame(:)) == 0.0_DP)) then
                     shp%ellipsoid_frame(:) = [1.0_DP, 0.0_DP, 0.0_DP, 0.0_DP]
                  else
                     shp%ellipsoid_frame(:) = shp%ellipsoid_frame(:) / norm2(shp%ellipsoid_frame(:))
                  end if
               end if
               shp%lmesh = (nv_col(r) > 0) .and. (nf_col(r) > 0)
               shp%lgravity = grav_col(r) /= 0
               if (shp%lmesh) then
                  allocate(shp%vert(NDIM, nv_col(r)), shp%face(3, nf_col(r)))
                  shp%vert(:,:) = 0.0_DP
                  shp%face(:,:) = 0
               end if
               self%shapes = [self%shapes, shp]
            end block
         end do
         deallocate(id_col, nv_col, nf_col, grav_col, a_col, b_col, c_col, q0, q1, q2, q3)
      end do
      call reader%close()
      nshape = size(self%shapes)
      if (nshape == 0) then
         deallocate(self%shapes)
         return
      end if
      if (.not. any(self%shapes(:)%lmesh)) return

      ! The vertices, in order for each body
      allocate(cursor(nshape))
      cursor(:) = 0
      path = trim(dataset_dir) // "/shape_vertices.arrows"
      call reader%open(path, nbatches, ncols, "swiftest_shape_read vertices")
      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "swiftest_shape_read vertices")
         if (nrows <= 0_I8B) cycle
         allocate(id_col(nrows), a_col(nrows), b_col(nrows), c_col(nrows))
         call reader%get_col("id", id_col, "swiftest_shape_read vertices")
         call reader%get_col("x",  a_col,  "swiftest_shape_read vertices")
         call reader%get_col("y",  b_col,  "swiftest_shape_read vertices")
         call reader%get_col("z",  c_col,  "swiftest_shape_read vertices")
         do r = 1_I8B, nrows
            k = shape_lookup(id_col(r))
            if (cursor(k) >= size(self%shapes(k)%vert, 2)) call bad_count("shape_vertices.arrows", id_col(r))
            cursor(k) = cursor(k) + 1
            self%shapes(k)%vert(:, cursor(k)) = [a_col(r), b_col(r), c_col(r)]
         end do
         deallocate(id_col, a_col, b_col, c_col)
      end do
      call reader%close()
      do k = 1, nshape
         if (self%shapes(k)%lmesh) then
            if (cursor(k) /= size(self%shapes(k)%vert, 2)) call bad_count("shape_vertices.arrows", self%shapes(k)%id)
         end if
      end do

      ! The faces, in order for each body
      cursor(:) = 0
      path = trim(dataset_dir) // "/shape_faces.arrows"
      call reader%open(path, nbatches, ncols, "swiftest_shape_read faces")
      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "swiftest_shape_read faces")
         if (nrows <= 0_I8B) cycle
         allocate(id_col(nrows), i1(nrows), i2(nrows), i3(nrows))
         call reader%get_col("id", id_col, "swiftest_shape_read faces")
         call reader%get_col("v1", i1,     "swiftest_shape_read faces")
         call reader%get_col("v2", i2,     "swiftest_shape_read faces")
         call reader%get_col("v3", i3,     "swiftest_shape_read faces")
         do r = 1_I8B, nrows
            k = shape_lookup(id_col(r))
            if (cursor(k) >= size(self%shapes(k)%face, 2)) call bad_count("shape_faces.arrows", id_col(r))
            cursor(k) = cursor(k) + 1
            self%shapes(k)%face(:, cursor(k)) = [i1(r), i2(r), i3(r)] + 1
         end do
         deallocate(id_col, i1, i2, i3)
      end do
      call reader%close()
      do k = 1, nshape
         if (.not. self%shapes(k)%lmesh) cycle
         if (cursor(k) /= size(self%shapes(k)%face, 2)) call bad_count("shape_faces.arrows", self%shapes(k)%id)
         ntot = size(self%shapes(k)%vert, 2)
         if (any(self%shapes(k)%face(:,:) < 1) .or. any(self%shapes(k)%face(:,:) > ntot)) then
            write(ERROR_UNIT, '(A,I0)') "Error in shape_faces.arrows: a face names a vertex the mesh does not have, body ", &
                                        self%shapes(k)%id
            call base_util_exit(FAILURE, param%display_unit)
         end if
      end do

      return

   contains

      function shape_lookup(id) result(k)
         !! Index in shapes of the shape of a body, which must have one with a mesh
         implicit none
         integer(I4B), intent(in) :: id
         integer(I4B)             :: k

         k = findloc(self%shapes(:)%id, id, dim=1)
         if (k == 0) then
            write(ERROR_UNIT, '(A,I0)') "Error in the shape streams: no row in shapes.arrows for body ", id
            call base_util_exit(FAILURE, param%display_unit)
         else if (.not. self%shapes(k)%lmesh) then
            write(ERROR_UNIT, '(A,I0)') "Error in the shape streams: shapes.arrows gives no mesh for body ", id
            call base_util_exit(FAILURE, param%display_unit)
         end if
      end function shape_lookup

      subroutine bad_count(stream, id)
         !! Stops on a mesh whose rows do not match the counts of shapes.arrows
         implicit none
         character(len=*), intent(in) :: stream
         integer(I4B),     intent(in) :: id

         write(ERROR_UNIT, '(A,I0)') "Error in " // stream // ": the rows do not match the counts in shapes.arrows, body ", id
         call base_util_exit(FAILURE, param%display_unit)
      end subroutine bad_count

   end subroutine swiftest_shape_read


   module subroutine swiftest_shape_write(self, outdir)
      !! author: David A. Minton
      !!
      !! Writes the shapes of the bodies to an output dataset in the layout swiftest_shape_read reads. Nothing is written
      !! when there are none.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in) :: self
      character(len=*),             intent(in) :: outdir
      ! Internals
      type(arrow_schema) :: schema
      type(arrow_writer) :: writer
      integer(I4B) :: k, n, nv, nf, iv, ifc
      integer(I4B), dimension(:), allocatable :: id_col, nv_col, nf_col, grav_col, i1, i2, i3
      real(DP), dimension(:), allocatable :: a_col, b_col, c_col, q0, q1, q2, q3
      real(DP) :: qnan

      if (.not. allocated(self%shapes)) return
      n = size(self%shapes)
      if (n == 0) return
      qnan = ieee_value(qnan, IEEE_QUIET_NAN)

      allocate(id_col(n), nv_col(n), nf_col(n), grav_col(n), a_col(n), b_col(n), c_col(n), q0(n), q1(n), q2(n), q3(n))
      nv = 0
      nf = 0
      do k = 1, n
         associate(shp => self%shapes(k))
            id_col(k) = shp%id
            if (shp%lellipsoid) then
               a_col(k) = shp%semi(1); b_col(k) = shp%semi(2); c_col(k) = shp%semi(3)
            else
               a_col(k) = qnan; b_col(k) = qnan; c_col(k) = qnan
            end if
            q0(k) = shp%ellipsoid_frame(1); q1(k) = shp%ellipsoid_frame(2)
            q2(k) = shp%ellipsoid_frame(3); q3(k) = shp%ellipsoid_frame(4)
            nv_col(k) = 0
            nf_col(k) = 0
            if (shp%lmesh) then
               nv_col(k) = size(shp%vert, 2)
               nf_col(k) = size(shp%face, 2)
            end if
            grav_col(k) = merge(1, 0, shp%lgravity)
            nv = nv + nv_col(k)
            nf = nf + nf_col(k)
         end associate
      end do
      call schema%init(11_I4B, "swiftest_shape_write shapes")
      call schema%set_col(1_I4B,  "id",    ARROW_INT32)
      call schema%set_col(2_I4B,  "a",     ARROW_FLOAT64)
      call schema%set_col(3_I4B,  "b",     ARROW_FLOAT64)
      call schema%set_col(4_I4B,  "c",     ARROW_FLOAT64)
      call schema%set_col(5_I4B,  "q0",    ARROW_FLOAT64)
      call schema%set_col(6_I4B,  "q1",    ARROW_FLOAT64)
      call schema%set_col(7_I4B,  "q2",    ARROW_FLOAT64)
      call schema%set_col(8_I4B,  "q3",    ARROW_FLOAT64)
      call schema%set_col(9_I4B,  "nvert", ARROW_INT32)
      call schema%set_col(10_I4B, "nface", ARROW_INT32)
      call schema%set_col(11_I4B, "gravity", ARROW_INT32)
      call writer%open(trim(outdir) // "/shapes.arrows", schema, lappend=.false., call_identifier="swiftest_shape_write")
      call writer%begin_batch(int(n, kind=I8B), "swiftest_shape_write")
      call writer%set_col(1_I4B,  id_col, "swiftest_shape_write")
      call writer%set_col(2_I4B,  a_col,  "swiftest_shape_write")
      call writer%set_col(3_I4B,  b_col,  "swiftest_shape_write")
      call writer%set_col(4_I4B,  c_col,  "swiftest_shape_write")
      call writer%set_col(5_I4B,  q0,     "swiftest_shape_write")
      call writer%set_col(6_I4B,  q1,     "swiftest_shape_write")
      call writer%set_col(7_I4B,  q2,     "swiftest_shape_write")
      call writer%set_col(8_I4B,  q3,     "swiftest_shape_write")
      call writer%set_col(9_I4B,  nv_col, "swiftest_shape_write")
      call writer%set_col(10_I4B, nf_col, "swiftest_shape_write")
      call writer%set_col(11_I4B, grav_col, "swiftest_shape_write")
      call writer%write_batch("swiftest_shape_write")
      call writer%close("swiftest_shape_write")
      call schema%destroy()
      deallocate(id_col, a_col, b_col, c_col)
      if (nv == 0) return

      ! The vertices
      allocate(id_col(nv), a_col(nv), b_col(nv), c_col(nv))
      iv = 0
      do k = 1, n
         if (.not. self%shapes(k)%lmesh) cycle
         nf = size(self%shapes(k)%vert, 2)
         id_col(iv + 1:iv + nf) = self%shapes(k)%id
         a_col(iv + 1:iv + nf) = self%shapes(k)%vert(1, :)
         b_col(iv + 1:iv + nf) = self%shapes(k)%vert(2, :)
         c_col(iv + 1:iv + nf) = self%shapes(k)%vert(3, :)
         iv = iv + nf
      end do
      call schema%init(4_I4B, "swiftest_shape_write vertices")
      call schema%set_col(1_I4B, "id", ARROW_INT32)
      call schema%set_col(2_I4B, "x",  ARROW_FLOAT64)
      call schema%set_col(3_I4B, "y",  ARROW_FLOAT64)
      call schema%set_col(4_I4B, "z",  ARROW_FLOAT64)
      call writer%open(trim(outdir) // "/shape_vertices.arrows", schema, lappend=.false., &
                       call_identifier="swiftest_shape_write")
      call writer%begin_batch(int(nv, kind=I8B), "swiftest_shape_write")
      call writer%set_col(1_I4B, id_col, "swiftest_shape_write")
      call writer%set_col(2_I4B, a_col,  "swiftest_shape_write")
      call writer%set_col(3_I4B, b_col,  "swiftest_shape_write")
      call writer%set_col(4_I4B, c_col,  "swiftest_shape_write")
      call writer%write_batch("swiftest_shape_write")
      call writer%close("swiftest_shape_write")
      call schema%destroy()
      deallocate(id_col)

      ! The faces, counted from 0
      nf = sum(nf_col)
      allocate(id_col(nf), i1(nf), i2(nf), i3(nf))
      ifc = 0
      do k = 1, n
         if (.not. self%shapes(k)%lmesh) cycle
         iv = size(self%shapes(k)%face, 2)
         id_col(ifc + 1:ifc + iv) = self%shapes(k)%id
         i1(ifc + 1:ifc + iv) = self%shapes(k)%face(1, :) - 1
         i2(ifc + 1:ifc + iv) = self%shapes(k)%face(2, :) - 1
         i3(ifc + 1:ifc + iv) = self%shapes(k)%face(3, :) - 1
         ifc = ifc + iv
      end do
      call schema%init(4_I4B, "swiftest_shape_write faces")
      call schema%set_col(1_I4B, "id", ARROW_INT32)
      call schema%set_col(2_I4B, "v1", ARROW_INT32)
      call schema%set_col(3_I4B, "v2", ARROW_INT32)
      call schema%set_col(4_I4B, "v3", ARROW_INT32)
      call writer%open(trim(outdir) // "/shape_faces.arrows", schema, lappend=.false., &
                       call_identifier="swiftest_shape_write")
      call writer%begin_batch(int(nf, kind=I8B), "swiftest_shape_write")
      call writer%set_col(1_I4B, id_col, "swiftest_shape_write")
      call writer%set_col(2_I4B, i1,     "swiftest_shape_write")
      call writer%set_col(3_I4B, i2,     "swiftest_shape_write")
      call writer%set_col(4_I4B, i3,     "swiftest_shape_write")
      call writer%write_batch("swiftest_shape_write")
      call writer%close("swiftest_shape_write")
      call schema%destroy()

      return
   end subroutine swiftest_shape_write


   module subroutine swiftest_shape_setup(self, param)
      !! author: David A. Minton
      !!
      !! Chooses what stands in for each body with a shape under the collision geometry: under SHAPE its mesh, or else its
      !! ellipsoid; under ELLIPSOID its ellipsoid; else its sphere. Sets up the queries of the shapes in use and indexes
      !! them by body id.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self
      class(swiftest_parameters),   intent(inout) :: param
      ! Internals
      integer(I4B) :: k, ierr, idx
      character(len=STRMAX) :: errmsg

      param%nfacet_state = 0
      self%facet_time = self%t
      self%lshape_collisions = .false.
      self%ishape_gravity = 0
      if (allocated(self%shape_of_id)) deallocate(self%shape_of_id)
      if (.not. allocated(self%shapes)) return
      do k = 1, size(self%shapes)
         associate(shp => self%shapes(k))
            shp%igeom = 0
            if (shp%lellipsoid) call shp%ellipsoid%setup(shp%semi, rigid_body_quat_to_matrix(shp%ellipsoid_frame))
            select case (param%icollision_geometry)
            case (COLLISION_GEOMETRY_SHAPE)
               if (shp%lmesh) then
                  shp%igeom = COLLISION_GEOMETRY_SHAPE
               else if (shp%lellipsoid) then
                  shp%igeom = COLLISION_GEOMETRY_ELLIPSOID
               end if
            case (COLLISION_GEOMETRY_ELLIPSOID)
               if (shp%lellipsoid) shp%igeom = COLLISION_GEOMETRY_ELLIPSOID
            end select
            if (shp%lmesh .and. (param%lfacet_radiation .or. shp%igeom == COLLISION_GEOMETRY_SHAPE)) then
               if (param%lfacet_radiation) then
                  idx = self%body_registry%find(shp%id)
                  if (idx > 0) then
                     if (self%body_registry%gamma(idx) > 0) then
                        shp%heat_offset = param%nfacet_state
                        param%nfacet_state = param%nfacet_state + 1 + FACET_LAYERS * size(shp%face,2)
                     end if
                  end if
               end if
               call shp%mesh%setup(shp%vert, shp%face, merge(MESH_GRID_CELLS, 0_I4B, &
                                   shp%igeom == COLLISION_GEOMETRY_SHAPE), ierr, errmsg)
               if (ierr /= 0) then
                  write(ERROR_UNIT, '(A,I0,A)') "Error in the mesh of body ", shp%id, ": " // trim(errmsg)
                  call base_util_exit(FAILURE, param%display_unit)
               end if
            end if
            select case (shp%igeom)
            case (COLLISION_GEOMETRY_SHAPE)
               shp%r_in = shp%mesh%r_in
               shp%r_out = shp%mesh%r_out
            case (COLLISION_GEOMETRY_ELLIPSOID)
               shp%r_in = shp%ellipsoid%r_in
               shp%r_out = shp%ellipsoid%r_out
            end select
            if (shp%igeom > 0) self%lshape_collisions = .true.
         end associate
      end do
      if (allocated(self%facet_state)) then
         if (size(self%facet_state) /= param%nfacet_state) then
            write(ERROR_UNIT, '(A)') "Incompatible facet temperature state on restart"
            call base_util_exit(FAILURE, param%display_unit)
         end if
      else if (param%nfacet_state > 0) then
         allocate(self%facet_state(param%nfacet_state), source=0.0_DP)
      end if
      call swiftest_shape_index_build(self)
      call gravity_setup()

      return

   contains

      subroutine gravity_setup()
         !! Sets up the gravity of the mesh of each massive body, if its shape gives its gravity
         implicit none
         integer(I4B) :: i, b, ifig
         real(DP) :: radius
         real(DP), dimension(NDIM, NDIM) :: inertia

         self%ishape_gravity = 0
         do k = 1, size(self%shapes)
            associate(shp => self%shapes(k))
               if (.not. shp%lgravity) cycle
               if (shp%id == 0) then
                  self%ishape_gravity = k
                  radius = self%cb%radius
                  if (.not. allocated(self%cb%c_lm)) call base_util_exit(FAILURE, param%display_unit)
               else
                  ! A restart may retain the shape of a body no longer present.
                  b = findloc(self%pl%id(:self%pl%nbody), shp%id, dim=1)
                  if (b == 0) cycle
                  ifig = self%figure_index(shp%id)
                  if (ifig == 0) then
                     write(ERROR_UNIT, '(A,I0)') "Missing spherical harmonics for mesh gravity on body ", shp%id
                     call base_util_exit(FAILURE, param%display_unit)
                  end if
                  if (.not. allocated(self%figures(ifig)%c_lm)) call base_util_exit(FAILURE, param%display_unit)
                  radius = self%pl%radius(b)
               end if
               if (.not. shp%lmesh .or. radius <= 0) then
                  write(ERROR_UNIT, '(A,I0)') "Mesh gravity requires a mesh and positive radius on body ", shp%id
                  call base_util_exit(FAILURE, param%display_unit)
               end if
               call shp%field%setup(shp%vert, shp%face, ierr, errmsg)
               if (ierr /= 0) then
                  write(ERROR_UNIT, '(A)') "Error in the mesh of the body's gravity: " // trim(errmsg)
                  call base_util_exit(FAILURE, param%display_unit)
               end if
               ! The degree-2 field of the uniform body of the mesh, from its inertia tensor per M R^2 (the mesh's, not the
               ! body's c_lm, which a figure that responds has changed by a restart)
               associate(sm => shp%field%second_moment)
                  inertia(:,:) = -sm(:,:)
                  do i = 1, NDIM
                     inertia(i, i) = inertia(i, i) + (sm(1, 1) + sm(2, 2) + sm(3, 3))
                  end do
               end associate
               shp%c2_mesh(:) = rigid_body_inertia_stokes(inertia / (shp%field%volume * radius**2))
               shp%r_grav_in = param%shape_gravity_inner * shp%field%r_out
               shp%r_grav_out = param%shape_gravity_outer * shp%field%r_out
            end associate
         end do

         return
      end subroutine gravity_setup

   end subroutine swiftest_shape_setup


   module subroutine swiftest_shape_index_build(self)
      !! author: David A. Minton
      !!
      !! Indexes the shapes by the ids of their bodies, from 0 for the central body
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self
      ! Internals
      integer(I4B) :: k, nid

      if (allocated(self%shape_of_id)) deallocate(self%shape_of_id)
      if (.not. allocated(self%shapes)) return
      if (size(self%shapes) == 0) return
      nid = max(maxval(self%shapes(:)%id), 0)
      if (allocated(self%pl)) then
         if (self%pl%nbody > 0) nid = max(nid, maxval(self%pl%id(1:self%pl%nbody)))
      end if
      allocate(self%shape_of_id(0:nid))
      self%shape_of_id(:) = 0
      do k = 1, size(self%shapes)
         if (self%shapes(k)%id >= 0) self%shape_of_id(self%shapes(k)%id) = k
      end do

      return
   end subroutine swiftest_shape_index_build


   pure module function swiftest_shape_index(self, ipl) result(k)
      !! author: David A. Minton
      !!
      !! Index in shapes of the shape that stands in for a body in collision detection, 0 for its sphere
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in) :: self
      integer(I4B),                 intent(in) :: ipl
      integer(I4B)                             :: k
      ! Internals
      integer(I4B) :: id

      k = 0
      if (.not. self%lshape_collisions) return
      if (.not. allocated(self%shape_of_id)) return
      id = 0
      if (ipl > 0) id = self%pl%id(ipl)
      if ((id < 0) .or. (id > ubound(self%shape_of_id, 1))) return
      k = self%shape_of_id(id)
      if (k == 0) return
      if (self%shapes(k)%igeom == 0) then
         k = 0
      else if (ipl > 0) then
         ! With rigid rotation, a body's shape turns with its attitude. One without an attitude (the body a collision
         ! made, which takes the id of its largest impactor) stands in by its sphere.
         if (allocated(self%pl%attitude)) then
            if (all(self%pl%attitude(:, ipl) == 0.0_DP)) k = 0
         end if
      end if

      return
   end function swiftest_shape_index


   module function swiftest_shape_pair_hit(self, ipl, Gmtot, xr, vr, radius, t, dt) result(lhit)
      !! author: David A. Minton
      !!
      !! Whether a sphere touched the shape of a body during a step, with the pair on a two-body path. From the pair's
      !! state at the end of the step, its state at the start is found by drifting back; the closest approach over the step
      !! is at an end, or at the pericentre if the pair passed it (after a cheaper bound on how far it can have come from the
      !! speed its energy allows). A pair that never came within r_out + radius misses, and
      !! one that came within r_in + radius hits. The rest are tested along the path, seen from the body as it turns
      !! (body_shape_path_hit), whose bound on the path's distance from its chords comes from the largest acceleration,
      !! speed and distance over the step.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in) :: self
      integer(I4B),                 intent(in) :: ipl
      real(DP),                     intent(in) :: Gmtot
      real(DP), dimension(NDIM),    intent(in) :: xr
      real(DP), dimension(NDIM),    intent(in) :: vr
      real(DP),                     intent(in) :: radius
      real(DP),                     intent(in) :: t
      real(DP),                     intent(in) :: dt
      logical                                  :: lhit
      ! Internals
      type(shape_kepler_path) :: path
      integer(I4B) :: k, iflag
      real(DP), dimension(NDIM) :: x0, v0
      real(DP) :: r0, r1, rmin, rmax, a, e, q, vmax2, amax, wmag, dev, tau

      lhit = .false.
      k = swiftest_shape_index(self, ipl)
      if (k == 0) return
      associate(shp => self%shapes(k))
         r1 = norm2(xr)
         if (r1 <= shp%r_in + radius) then
            lhit = .true.
            return
         end if
         ! Since it was last within r_out + radius, the pair has been outside it, where its speed is at most
         ! sqrt(v**2 + 2 mu / (r_out + radius)) on its two-body orbit: farther than that over the step, it never was
         a = shp%r_out + radius
         if (r1 - a > dt * sqrt(dot_product(vr, vr) + 2.0_DP * Gmtot / a)) return

         ! The closest approach over the step
         x0(:) = xr(:)
         v0(:) = vr(:)
         call swiftest_drift_one(Gmtot, x0(1), x0(2), x0(3), v0(1), v0(2), v0(3), -dt, iflag)
         if (iflag /= 0) then
            x0(:) = xr(:) - vr(:) * dt
            v0(:) = vr(:)
         end if
         r0 = norm2(x0)
         rmin = min(r0, r1)
         if ((dot_product(x0, v0) < 0.0_DP) .and. (dot_product(xr, vr) > 0.0_DP)) then
            call swiftest_orbel_xv2aeq(Gmtot, xr(1), xr(2), xr(3), vr(1), vr(2), vr(3), a, e, q)
            rmin = min(rmin, q)
         end if
         if (rmin > shp%r_out + radius) return
         if (rmin <= shp%r_in + radius) then
            lhit = .true.
            return
         end if

         path%mu = Gmtot
         path%dt = dt
         path%tend = t
         path%x1(:) = xr(:)
         path%v1(:) = vr(:)
         call shape_body_frame(self, ipl, t, path%att, path%tatt, path%w)

         rmax = max(r0, r1)
         vmax2 = max(dot_product(vr, vr) + 2.0_DP * Gmtot * (1.0_DP / rmin - 1.0_DP / r1), 0.0_DP)
         amax = Gmtot / rmin**2
         wmag = norm2(path%w)
         dev = (amax + 2.0_DP * wmag * sqrt(vmax2) + wmag**2 * rmax) * dt**2 / 8.0_DP

         select case (shp%igeom)
         case (COLLISION_GEOMETRY_SHAPE)
            lhit = shp%mesh%path_hit(path, radius, dev, tau)
         case (COLLISION_GEOMETRY_ELLIPSOID)
            lhit = shp%ellipsoid%path_hit(path, radius, dev, tau)
         end select
      end associate

      return
   end function swiftest_shape_pair_hit


   module function swiftest_shape_cb_inside(self, rh, t) result(linside)
      !! author: David A. Minton
      !!
      !! Whether a point is inside the shape of the central body at a time. False if the central body has no shape in use.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in) :: self
      real(DP), dimension(NDIM),    intent(in) :: rh
      real(DP),                     intent(in) :: t
      logical                                  :: linside
      ! Internals
      integer(I4B) :: k
      real(DP), dimension(NDIM, NDIM) :: att
      real(DP), dimension(NDIM) :: w, xb
      real(DP) :: tatt

      linside = .false.
      k = swiftest_shape_index(self, 0)
      if (k == 0) return
      associate(shp => self%shapes(k))
         if (norm2(rh) > shp%r_out) return
         if (norm2(rh) <= shp%r_in) then
            linside = .true.
            return
         end if
         call shape_body_frame(self, 0, t, att, tatt, w)
         xb(:) = matmul(transpose(att), rotate_about(rh, w, -norm2(w) * (t - tatt)))
         select case (shp%igeom)
         case (COLLISION_GEOMETRY_SHAPE)
            linside = shp%mesh%inside(xb)
         case (COLLISION_GEOMETRY_ELLIPSOID)
            linside = shp%ellipsoid%inside(xb)
         end select
      end associate

      return
   end function swiftest_shape_cb_inside


   subroutine shape_body_frame(self, ipl, t, att, tatt, w)
      !! author: David A. Minton
      !!
      !! The body frame of a body near a time: its attitude att (body frame to inertial frame) at time tatt, and its angular
      !! velocity w, with which it turns from there. A massive body's attitude is that of the start of the step, which its
      !! free rotation follows (swiftest_spin_rigid_drift), unless the orbital step integrates it. The central body's is
      !! its attitude at t, or, without one, the frame of its field (shgrav_body_frame turned by its rotation phase). A body
      !! without an attitude keeps its shape fixed in the inertial frame.
      implicit none
      ! Arguments
      class(swiftest_nbody_system),    intent(in)  :: self
      integer(I4B),                    intent(in)  :: ipl
      real(DP),                        intent(in)  :: t
      real(DP), dimension(NDIM, NDIM), intent(out) :: att
      real(DP),                        intent(out) :: tatt
      real(DP), dimension(NDIM),       intent(out) :: w
      ! Internals
      real(DP), dimension(NDIM, NDIM) :: frame, spin
      real(DP) :: phase
      integer(I4B) :: i

      att(:,:) = 0.0_DP
      do i = 1, NDIM
         att(i, i) = 1.0_DP
      end do
      tatt = t
      w(:) = 0.0_DP
      if (ipl > 0) then
         associate(pl => self%pl)
            if (allocated(pl%rot)) w(:) = pl%rot(:, ipl) * DEG2RAD
            if (allocated(pl%attitude)) then
               if (any(pl%attitude(:, ipl) /= 0.0_DP)) then
                  att(:,:) = rigid_body_quat_to_matrix(pl%attitude(:, ipl))
                  if (.not. self%lrotation_in_orbits) tatt = self%t
                  return
               end if
            end if
            w(:) = 0.0_DP
         end associate
      else
         associate(cb => self%cb)
            w(:) = cb%rot(:) * DEG2RAD
            if (cb%is_rigid()) then
               att(:,:) = rigid_body_quat_to_matrix(cb%attitude_at(t))
            else if (norm2(cb%rot(:)) > 0.0_DP) then
               frame(:,:) = shgrav_body_frame(cb%rot)
               phase = cb%rotphase_at(t) * DEG2RAD
               spin(:,:) = 0.0_DP
               spin(1, 1) = cos(phase); spin(1, 2) = -sin(phase)
               spin(2, 1) = sin(phase); spin(2, 2) =  cos(phase)
               spin(3, 3) = 1.0_DP
               att(:,:) = matmul(transpose(frame), spin)
            end if
         end associate
      end if

      return
   end subroutine shape_body_frame


   pure function rotate_about(x, w, angle) result(y)
      !! author: David A. Minton
      !!
      !! Turns a vector by an angle about the direction of w (Rodrigues' formula); w = 0 leaves it as it is
      implicit none
      real(DP), dimension(NDIM), intent(in) :: x     !! The vector
      real(DP), dimension(NDIM), intent(in) :: w     !! The axis, any length
      real(DP),                  intent(in) :: angle !! The angle (rad)
      real(DP), dimension(NDIM)             :: y     !! The turned vector
      real(DP), dimension(NDIM) :: kv
      real(DP) :: wmag, c, s

      wmag = norm2(w)
      if ((wmag == 0.0_DP) .or. (angle == 0.0_DP)) then
         y(:) = x(:)
         return
      end if
      kv(:) = w(:) / wmag
      c = cos(angle)
      s = sin(angle)
      y(:) = x(:) * c + [kv(2) * x(3) - kv(3) * x(2), kv(3) * x(1) - kv(1) * x(3), kv(1) * x(2) - kv(2) * x(1)] * s &
             + kv(:) * dot_product(kv, x) * (1.0_DP - c)
   end function rotate_about


   function shape_kepler_path_at(self, t) result(x)
      !! author: David A. Minton
      !!
      !! The relative position at fraction t of the step, in the body's frame: drifted back from the end of the step on the
      !! two-body orbit (on a straight line if the drift fails), then turned back with the body
      implicit none
      class(shape_kepler_path), intent(in) :: self
      real(DP),                 intent(in) :: t
      real(DP), dimension(NDIM)            :: x
      ! Internals
      real(DP), dimension(NDIM) :: xi, vi
      real(DP) :: h
      integer(I4B) :: iflag

      h = -(1.0_DP - t) * self%dt
      xi(:) = self%x1(:)
      vi(:) = self%v1(:)
      if (h /= 0.0_DP) then
         call swiftest_drift_one(self%mu, xi(1), xi(2), xi(3), vi(1), vi(2), vi(3), h, iflag)
         if (iflag /= 0) xi(:) = self%x1(:) + self%v1(:) * h
      end if
      x(:) = matmul(transpose(self%att), rotate_about(xi, self%w, -norm2(self%w) * (self%tend + h - self%tatt)))
   end function shape_kepler_path_at

   module subroutine swiftest_shape_cb_field(self, phase, axis, r, acc, lmask, pot)
      !! author: David A. Minton
      !!
      !! The central body's field beyond its monopole when its shape gives its gravity. Inside r_grav_in it is the field of
      !! a uniform body of its mesh (body_shape_field), exact near and on the body, where the spherical harmonics diverge
      !! (inside the sphere that holds the shape); beyond r_grav_out it is the spherical harmonics' (shgrav_acc_points);
      !! between the two the potentials are blended,
      !!
      !! $$ U = w U_p + (1 - w) U_s, \qquad \nabla U = w \nabla U_p + (1 - w) \nabla U_s + (U_p - U_s) \nabla w, $$
      !!
      !! with the weight $w = 1 - S(u)$ of the radius alone, $u = (r - r_\mathrm{in}) / (r_\mathrm{out} - r_\mathrm{in})$
      !! and $S(u) = 35 u^4 - 84 u^5 + 70 u^6 - 20 u^7$, whose first three derivatives vanish at both ends. The acceleration
      !! is the exact gradient of the potential, so the field stays conservative across the shell: a blend of the
      !! accelerations without the $\nabla w$ term would not be the gradient of anything, and the energy would drift.
      !!
      !! The mesh is in the body frame of the harmonics (the frame of shgrav_body_frame turned by the rotation phase).
      !! Its density is uniform, the central body's mass over the mesh's volume.
      !!
      !! A figure that responds to its spin and the tides (swiftest_figure_deform) changes the degree-2 terms of c_lm. The
      !! mesh is the shape the body is observed to have, and the frozen part of its figure that shape less its response at
      !! the start (swiftest_figure_start), so the near field is the mesh's plus the degree-2 field of the change of the
      !! figure since then: of c_lm's degree-2 terms less those of the mesh (c2_mesh), zero at the start. The harmonics
      !! farther out have the change already.
      implicit none
      ! Arguments
      class(swiftest_nbody_system),         intent(in)    :: self
      real(DP),                             intent(in)    :: phase
      real(DP), dimension(NDIM),            intent(in)    :: axis
      real(DP), dimension(:,:),             intent(in)    :: r
      real(DP), dimension(:,:),             intent(inout) :: acc
      logical,  dimension(:),     optional, intent(in)    :: lmask
      real(DP), dimension(:),     optional, intent(inout) :: pot
      call swiftest_shape_field(self%shapes(self%ishape_gravity), self%cb%Gmass, self%cb%radius, self%cb%c_lm, &
                                self%figure_cb > 0, phase, axis, r, acc, lmask, pot)
   end subroutine swiftest_shape_cb_field

   module subroutine swiftest_shape_field(shp, gm, radius, clm, responding, phase, axis, r, acc, lmask, pot)
      !! One rotating polyhedron, its far field, and the change in its degree-two field due to deformation.
      implicit none
      type(swiftest_shape), intent(in) :: shp
      real(DP), intent(in) :: gm, radius, clm(:,:,:), phase, axis(NDIM), r(:,:)
      logical, intent(in) :: responding
      real(DP), intent(inout) :: acc(:,:)
      logical, optional, intent(in) :: lmask(:)
      real(DP), optional, intent(inout) :: pot(:)
      ! Internals
      integer(I4B) :: n, np, i, j
      logical,  dimension(:),   allocatable :: lsel, lsh
      integer(I4B), dimension(:), allocatable :: idx
      real(DP), dimension(:),   allocatable :: rmag, psh, up
      real(DP), dimension(:,:), allocatable :: xb, ab, rp, ad
      real(DP), dimension(:),   allocatable :: pd
      real(DP), dimension(3, 3, 2) :: dclm
      real(DP), dimension(5) :: dc2
      logical :: ldelta
      real(DP), dimension(NDIM, NDIM) :: E
      real(DP), dimension(NDIM) :: rl, al, ap
      real(DP) :: cp, sp, grho, r1, r2, h, u, w, dwdr, upp, usp, rj

      n = size(r, 2)
      if (n == 0) return

         r1 = shp%r_grav_in
         r2 = shp%r_grav_out
         allocate(lsel(n), lsh(n), rmag(n), psh(n))
         lsel(:) = .true.
         if (present(lmask)) lsel(:) = lmask(1:n)
         do j = 1, n
            rmag(j) = norm2(r(:, j))
         end do
         psh(:) = 0.0_DP

         ! The spherical harmonics, beyond the inner radius
         lsh(:) = lsel(:) .and. (rmag(:) > r1)
         if (any(lsh)) call shgrav_acc_points(gm, radius, phase * DEG2RAD, axis, clm, r, acc, lsh, pot=psh)
         if (present(pot)) then
            do j = 1, n
               if (lsh(j)) pot(j) = psh(j)
            end do
         end if

         ! The mesh, inside the outer radius
         np = count(lsel(:) .and. (rmag(:) < r2))
         if (np == 0) return
         allocate(idx(np), xb(NDIM, np), ab(NDIM, np), up(np))
         E = shgrav_body_frame(axis)
         cp = cos(phase * DEG2RAD)
         sp = sin(phase * DEG2RAD)
         i = 0
         do j = 1, n
            if (.not. (lsel(j) .and. (rmag(j) < r2))) cycle
            i = i + 1
            idx(i) = j
            ! Into the field's frame, then turned back by the rotation phase into the body frame
            rl(:) = E(:, 1) * r(1, j) + E(:, 2) * r(2, j) + E(:, 3) * r(3, j)
            xb(:, i) = [cp * rl(1) + sp * rl(2), -sp * rl(1) + cp * rl(2), rl(3)]
         end do
         grho = gm / shp%field%volume
         call shp%field%points(grho, xb, ab, up)

         ! The change of a figure that responds, of degree 2
         ldelta = .false.
         if (responding) then
            dc2(:) = [sqrt(5.0_DP) * clm(1, 3, 1), sqrt(5.0_DP / 3) * clm(2, 3, 1), &
                      sqrt(5.0_DP / 3) * clm(2, 3, 2), sqrt(5.0_DP / 12) * clm(3, 3, 1), &
                      sqrt(5.0_DP / 12) * clm(3, 3, 2)] - shp%c2_mesh(:)
            ldelta = any(dc2(:) /= 0.0_DP)
         end if
         if (ldelta) then
            dclm(:,:,:) = 0.0_DP
            dclm(1, 3, 1) = dc2(1) / sqrt(5.0_DP)
            dclm(2, 3, 1) = dc2(2) / sqrt(5.0_DP / 3)
            dclm(2, 3, 2) = dc2(3) / sqrt(5.0_DP / 3)
            dclm(3, 3, 1) = dc2(4) / sqrt(5.0_DP / 12)
            dclm(3, 3, 2) = dc2(5) / sqrt(5.0_DP / 12)
            allocate(rp(NDIM, np), ad(NDIM, np), pd(np))
            do i = 1, np
               rp(:, i) = r(:, idx(i))
            end do
            pd(:) = 0.0_DP
            call shgrav_acc_points(gm, radius, phase * DEG2RAD, axis, dclm, rp, ad, pot=pd)
         end if

         h = r2 - r1
         do i = 1, np
            j = idx(i)
            rj = rmag(j)
            ! Back to the reference frame
            al(:) = [cp * ab(1, i) - sp * ab(2, i), sp * ab(1, i) + cp * ab(2, i), ab(3, i)]
            ap(:) = E(1, :) * al(1) + E(2, :) * al(2) + E(3, :) * al(3)
            ! Beyond the monopole
            ap(:) = ap(:) + gm * r(:, j) / rj**3
            upp = up(i) - gm / rj
            if (ldelta) then
               ap(:) = ap(:) + ad(:, i)
               upp = upp - pd(i)
            end if
            if (rj <= r1) then
               acc(:, j) = ap(:)
               if (present(pot)) pot(j) = -upp
            else
               u = (rj - r1) / h
               w = 1.0_DP - u**4 * (35.0_DP + u * (-84.0_DP + u * (70.0_DP - 20.0_DP * u)))
               dwdr = -140.0_DP * u**3 * (1.0_DP - u)**3 / h
               ! The harmonics' potential beyond the monopole (shgrav's pot is the potential energy, -U)
               usp = -psh(j)
               acc(:, j) = w * ap(:) + (1.0_DP - w) * acc(:, j) + (upp - usp) * dwdr * r(:, j) / rj
               if (present(pot)) pot(j) = -(w * upp + (1.0_DP - w) * usp)
            end if
         end do

      return
   end subroutine swiftest_shape_field

end submodule s_swiftest_shape

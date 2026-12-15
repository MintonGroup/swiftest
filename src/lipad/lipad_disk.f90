! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(lipad) s_lipad_disk
   !! author: David A. Minton
   !!
   !! Methods for the LIPAD disk field: the statistical state of the planetesimal population on a grid of annuli and
   !! planetesimal sizes, from which the operators draw local densities, velocity dispersions, and size distributions.
   use swiftest
contains

   module subroutine lipad_disk_setup(self, lipad_param)
      !! author: David A. Minton
      !!
      !! Builds the annulus and size grids and allocates the field arrays. Both grids are logarithmically spaced, as in LIPAD.
      !! The size grid spans the smallest fragment radius to the radius of a planetesimal with the tracer threshold mass.
      !!
      !! Adapted from LIPAD routines grid_init and build_disk (Levison, Duncan & Thommes 2012, Section 2.1.1; swift_lipadBC.f)
      implicit none
      ! Arguments
      class(lipad_disk),      intent(inout) :: self
         !! LIPAD disk field object
      type(lipad_parameters), intent(in)    :: lipad_param
         !! LIPAD run configuration parameters
      ! Internals
      integer(I4B) :: k
      real(DP)     :: dlnr, dlns

      call self%dealloc()

      if ((lipad_param%rmin_disk <= 0.0_DP) .or. (lipad_param%rmax_disk <= lipad_param%rmin_disk)) then
         write(*, *) "LIPAD: invalid disk field radial range ", lipad_param%rmin_disk, lipad_param%rmax_disk
         call base_util_exit(FAILURE)
      end if
      if ((lipad_param%radius_frag_min <= 0.0_DP) .or. (lipad_param%radius_ps_max <= lipad_param%radius_frag_min)) then
         write(*, *) "LIPAD: invalid planetesimal size range ", lipad_param%radius_frag_min, lipad_param%radius_ps_max
         call base_util_exit(FAILURE)
      end if
      if ((lipad_param%nbin_r < 1) .or. (lipad_param%nbin_s < 1)) then
         write(*, *) "LIPAD: the disk field needs at least one annulus and one size bin"
         call base_util_exit(FAILURE)
      end if

      self%nbin_r = lipad_param%nbin_r
      self%nbin_s = lipad_param%nbin_s

      associate(nr => self%nbin_r, ns => self%nbin_s)
         allocate(self%r_edge(0:nr))
         allocate(self%r_center(nr))
         allocate(self%area(nr))
         allocate(self%s_edge(0:ns))

         dlnr = log(lipad_param%rmax_disk / lipad_param%rmin_disk) / nr
         do k = 0, nr
            self%r_edge(k) = lipad_param%rmin_disk * exp(k * dlnr)
         end do
         self%r_center(:) = sqrt(self%r_edge(0:nr - 1) * self%r_edge(1:nr))
         self%area(:) = PI * (self%r_edge(1:nr)**2 - self%r_edge(0:nr - 1)**2)
         self%ln_r_min = log(lipad_param%rmin_disk)
         self%dlnr_inv = 1.0_DP / dlnr

         dlns = log(lipad_param%radius_ps_max / lipad_param%radius_frag_min) / ns
         do k = 0, ns
            self%s_edge(k) = lipad_param%radius_frag_min * exp(k * dlns)
         end do
         self%ln_s_min = log(lipad_param%radius_frag_min)
         self%dlns_inv = 1.0_DP / dlns

         allocate(self%number(nr, ns))
         allocate(self%Gmass(nr, ns))
         allocate(self%radius_mean(nr, ns))
         allocate(self%radius2_mean(nr, ns))
         allocate(self%e_rms(nr, ns))
         allocate(self%inc_rms(nr, ns))
         allocate(self%scale_height(nr, ns))
         allocate(self%n0(nr, ns))
         allocate(self%ntracer(nr, ns))
         allocate(self%taus_mean(nr, ns))
         allocate(self%vr_mean(nr, ns))
         allocate(self%vz_mean(nr, ns))
         allocate(self%eta_mean(nr, ns))
         allocate(self%z_mean(nr, ns))
         allocate(self%vdisp(nr, ns))
         allocate(self%bmin_iso(nr, ns))
         allocate(self%liso(nr, ns))
         allocate(self%cell_start(nr * ns + 1))
         allocate(self%member(0), self%member_frac(0))
      end associate

      ! The new arrays are undefined everywhere, so the first reset must clear every cell
      self%ir_used_lo = 1
      self%ir_used_hi = self%nbin_r
      self%is_used_lo = 1
      self%is_used_hi = self%nbin_s
      call self%reset()

      return
   end subroutine lipad_disk_setup


   module subroutine lipad_disk_dealloc(self)
      !! author: David A. Minton
      !!
      !! Deallocates all allocatable arrays
      implicit none
      ! Arguments
      class(lipad_disk), intent(inout) :: self
         !! LIPAD disk field object

      self%nbin_r = 0
      self%nbin_s = 0
      self%ir_used_lo = 1
      self%ir_used_hi = 0
      self%is_used_lo = 1
      self%is_used_hi = 0
      if (allocated(self%r_edge)) deallocate(self%r_edge)
      if (allocated(self%r_center)) deallocate(self%r_center)
      if (allocated(self%area)) deallocate(self%area)
      if (allocated(self%s_edge)) deallocate(self%s_edge)
      if (allocated(self%number)) deallocate(self%number)
      if (allocated(self%Gmass)) deallocate(self%Gmass)
      if (allocated(self%radius_mean)) deallocate(self%radius_mean)
      if (allocated(self%radius2_mean)) deallocate(self%radius2_mean)
      if (allocated(self%e_rms)) deallocate(self%e_rms)
      if (allocated(self%inc_rms)) deallocate(self%inc_rms)
      if (allocated(self%scale_height)) deallocate(self%scale_height)
      if (allocated(self%n0)) deallocate(self%n0)
      if (allocated(self%ntracer)) deallocate(self%ntracer)
      if (allocated(self%taus_mean)) deallocate(self%taus_mean)
      if (allocated(self%vr_mean)) deallocate(self%vr_mean)
      if (allocated(self%vz_mean)) deallocate(self%vz_mean)
      if (allocated(self%eta_mean)) deallocate(self%eta_mean)
      if (allocated(self%z_mean)) deallocate(self%z_mean)
      if (allocated(self%vdisp)) deallocate(self%vdisp)
      if (allocated(self%bmin_iso)) deallocate(self%bmin_iso)
      if (allocated(self%liso)) deallocate(self%liso)
      if (allocated(self%cell_start)) deallocate(self%cell_start)
      if (allocated(self%member)) deallocate(self%member)
      if (allocated(self%member_frac)) deallocate(self%member_frac)
      self%nmember = 0

      return
   end subroutine lipad_disk_dealloc


   module subroutine lipad_disk_reset(self)
      !! author: David A. Minton
      !!
      !! Zeros the accumulated field. Only the block of cells that may hold nonzero values is cleared; the rest is already
      !! zero.
      implicit none
      ! Arguments
      class(lipad_disk), intent(inout) :: self
         !! LIPAD disk field object

      associate(rlo => self%ir_used_lo, rhi => self%ir_used_hi, slo => self%is_used_lo, shi => self%is_used_hi)
         if ((rhi >= rlo) .and. (shi >= slo)) then
            self%number(rlo:rhi, slo:shi) = 0.0_DP
            self%Gmass(rlo:rhi, slo:shi) = 0.0_DP
            self%radius_mean(rlo:rhi, slo:shi) = 0.0_DP
            self%radius2_mean(rlo:rhi, slo:shi) = 0.0_DP
            self%e_rms(rlo:rhi, slo:shi) = 0.0_DP
            self%inc_rms(rlo:rhi, slo:shi) = 0.0_DP
            self%scale_height(rlo:rhi, slo:shi) = 0.0_DP
            self%n0(rlo:rhi, slo:shi) = 0.0_DP
            self%ntracer(rlo:rhi, slo:shi) = 0
            self%taus_mean(rlo:rhi, slo:shi) = 0.0_DP
            self%vr_mean(rlo:rhi, slo:shi) = 0.0_DP
            self%vz_mean(rlo:rhi, slo:shi) = 0.0_DP
            self%eta_mean(rlo:rhi, slo:shi) = 0.0_DP
            self%z_mean(rlo:rhi, slo:shi) = 0.0_DP
            self%vdisp(rlo:rhi, slo:shi) = 0.0_DP
            self%bmin_iso(rlo:rhi, slo:shi) = 0.0_DP
            self%liso(rlo:rhi, slo:shi) = .false.
         end if
      end associate
      self%ir_used_lo = 1
      self%ir_used_hi = 0
      self%is_used_lo = 1
      self%is_used_hi = 0
      if (allocated(self%cell_start)) self%cell_start(:) = 1
      self%nmember = 0
      self%lflow = .false.

      return
   end subroutine lipad_disk_reset


   module subroutine lipad_disk_build(self, pl, GMcb, taus_cut)
      !! author: David A. Minton
      !!
      !! Rebuilds the disk field from the current orbits of the tracers. Each tracer is spread over the annuli between its
      !! pericenter and apocenter, weighted by the fraction of its period spent in each, and accumulates the number, mass,
      !! size moments, and mean square eccentricity and inclination of the planetesimals it represents. The vertical scale
      !! height follows from the rms inclination, \( h = r\, i_{rms} / \sqrt{2} \), floored at the mean planetesimal radius
      !! as in LIPAD.
      !!
      !! It also records the members of each cell, the tracers whose orbits cross it and the fraction of their period they
      !! spend there, from which the collision and stirring operators draw interlopers.
      !!
      !! This replaces LIPAD's instantaneous binning and per-cell history lists (routines build_disk and col_update) with an
      !! orbit-averaged estimate that depends only on the current state. Dust tracers do not contribute, since they take no
      !! part in collisions or stirring between tracers.
      !!
      !! The caller must update the tracer orbital elements (pl%xv2aei) before calling this method.
      !!
      !! Mean flow (LIPAD_SHORT_TSTOP): if GMcb is given, each cell also gets the number-weighted means of the Stokes number
      !! \( \tau_s = \Omega t_s \) of its planetesimals (from pl%tstop and the tracer's semimajor axis), of their radial
      !! velocity, of their vertical velocity times the sign of z, of their fractional departure from circular speed, and of
      !! |z|, and the one-dimensional velocity dispersion about that mean flow. Cells whose mean Stokes number is at most
      !! taus_cut move with the gas (lipad_disk_coupled): their scale height is the mean |z| of their planetesimals rather
      !! than \( r\, i_{rms} / \sqrt{2} \), and the operators take their mean flow from these moments, as in LIPAD's
      !! build_disk.
      !!
      !! A tracer whose own Stokes number is at most taus_cut moves with the gas, and its osculating Kepler orbit (eccentric
      !! by about 2 eta, since the gas holds it below the circular speed) does not describe its path: all its weight goes
      !! to the annulus at its current distance from the axis, for every moment. LIPAD samples the positions and velocities
      !! of such a tracer along one orbit integrated with drag (bondi_drift_one), over which it stays near that distance,
      !! drifting inward and settling. Its drag-relaxed state is already the current one, since the N-body step integrates
      !! the drag (lipad_gas_drift_pl), so the current position and velocity stand in for the samples; the many tracers of
      !! a cell, at random phases, sample the averages along the orbit. Other tracers contribute their current velocity to
      !! every cell their orbit crosses, with the same weights as the other moments.
      !!
      !! Cost: the deposit is proportional to the number of (tracer, annulus) crossings, and the reset and finalize steps to 
      !! the block of annuli and size bins the tracers reach, so empty parts of the grid cost nothing.
      !!
      !! Prototype limitation: the deposit loop is serial. Parallelizing it needs either array reductions or a gather
      !! formulation (loop over annuli, each collecting the tracers whose orbits cross it).
      implicit none
      ! Arguments
      class(lipad_disk), intent(inout) :: self
         !! LIPAD disk field object
      class(lipad_pl),   intent(in)    :: pl
         !! LIPAD massive body object, with current orbital elements
      real(DP),          intent(in), optional :: GMcb
         !! G * mass of the central body. If present, the mean flow of each cell is also found
      real(DP),          intent(in), optional :: taus_cut
         !! Largest mean Stokes number of a cell that moves with the gas (default 1)
      ! Internals
      real(DP), parameter :: H_FLOOR_FACTOR = 1.0_DP
         !! Scale height floor in units of the mean planetesimal radius (LIPAD's default "zscale > this X radius")
      integer(I4B) :: i, ir, is, ir_lo, ir_hi, ir_min, ir_max, is_min, is_max, ncross, c, k
      real(DP)     :: frac, cdf_in, cdf_out, wnum, wmass, nps, rps, rps2, e2, inc2
      real(DP)     :: rcyl, vcl, vr, vp, vzs, zabs, taus, vr2, vz2, deta
      integer(I4B), dimension(:), allocatable :: cross_cell, cross_body, next
      real(DP),     dimension(:), allocatable :: cross_frac
      real(DP),     dimension(:,:), allocatable :: sum_vr2, sum_vz2
      logical      :: lflow, lpoint

      call self%reset()
      lflow = present(GMcb)
      self%lflow = lflow
      self%taus_cut = 1.0_DP
      if (present(taus_cut)) self%taus_cut = taus_cut
      if (pl%nbody == 0) return
      if (lflow) then
         allocate(sum_vr2(self%nbin_r, self%nbin_s), sum_vz2(self%nbin_r, self%nbin_s))
         sum_vr2(:,:) = 0.0_DP
         sum_vz2(:,:) = 0.0_DP
      end if
      ncross = 0
      allocate(cross_cell(pl%nbody), cross_body(pl%nbody), cross_frac(pl%nbody))

      ir_min = self%nbin_r + 1
      ir_max = 0
      is_min = self%nbin_s + 1
      is_max = 0
      associate(disk => self, nr => self%nbin_r, ns => self%nbin_s)
         do i = 1, pl%nbody
            if (pl%lipad_class(i) /= LIPAD_CLASS_TRACER) cycle
            if ((pl%a(i) <= 0.0_DP) .or. (pl%e(i) >= 1.0_DP)) cycle ! Unbound orbits are not part of the disk

            ! Per-tracer quantities, hoisted out of the annulus loop
            if (pl%mass_ps(i) > 0.0_DP) then
               nps = pl%mass(i) / pl%mass_ps(i)
            else
               nps = 1.0_DP
            end if
            rps = pl%radius_ps(i)
            rps2 = rps**2
            e2 = pl%e(i)**2
            inc2 = pl%inc(i)**2
            is = disk%bin_s(rps)
            lpoint = .false.
            if (lflow) then
               ! Current velocity in cylindrical coordinates, relative to circular motion where it is
               rcyl = hypot(pl%rh(1, i), pl%rh(2, i))
               if (rcyl > 0.0_DP) then
                  vcl = sqrt(GMcb / rcyl)
                  vr = (pl%vh(1, i) * pl%rh(1, i) + pl%vh(2, i) * pl%rh(2, i)) / rcyl
                  vp = (pl%vh(2, i) * pl%rh(1, i) - pl%vh(1, i) * pl%rh(2, i)) / rcyl
                  deta = (vp - vcl) / vcl
               else
                  vr = 0.0_DP
                  deta = 0.0_DP
               end if
               vzs = sign(1.0_DP, pl%rh(3, i)) * pl%vh(3, i)
               zabs = abs(pl%rh(3, i))
               vr2 = vr**2
               vz2 = pl%vh(3, i)**2
               taus = pl%tstop(i) * sqrt(GMcb / pl%a(i)**3)
               ! A tracer that moves with the gas stays near its distance from the axis: its osculating Kepler orbit, 
               ! eccentric by about 2 eta for a body held below the circular speed, does not describe its path
               lpoint = (taus <= self%taus_cut) .and. (rcyl > 0.0_DP)
            end if

            ! Range of annuli crossed by the orbit, or the one annulus of a tracer that moves with the gas
            if (lpoint) then
               ir_lo = annulus_index(rcyl)
               ir_hi = ir_lo
            else
               ir_lo = annulus_index(pl%a(i) * (1.0_DP - pl%e(i)))
               ir_hi = annulus_index(pl%a(i) * (1.0_DP + pl%e(i)))
            end if
            if ((ir_hi < 1) .or. (ir_lo > nr)) cycle
            ir_lo = max(ir_lo, 1)
            ir_hi = min(ir_hi, nr)
            ir_min = min(ir_min, ir_lo)
            ir_max = max(ir_max, ir_hi)
            is_min = min(is_min, is)
            is_max = max(is_max, is)

            ! The fraction of the orbit in each annulus is a difference of the radial CDF at its edges. Each edge is shared 
            ! by two neighboring annuli, so the CDF is evaluated once per edge
            if (.not. lpoint) cdf_in = lipad_kernel_orbit_radial_cdf(pl%a(i), pl%e(i), disk%r_edge(ir_lo - 1))
            do ir = ir_lo, ir_hi
               if (lpoint) then
                  frac = 1.0_DP
               else
                  cdf_out = lipad_kernel_orbit_radial_cdf(pl%a(i), pl%e(i), disk%r_edge(ir))
                  frac = cdf_out - cdf_in
                  cdf_in = cdf_out
               end if
               if (frac <= 0.0_DP) cycle
               wnum = frac * nps
               wmass = frac * pl%Gmass(i)
               disk%number(ir, is) = disk%number(ir, is) + wnum
               disk%Gmass(ir, is) = disk%Gmass(ir, is) + wmass
               disk%radius_mean(ir, is) = disk%radius_mean(ir, is) + wnum * rps
               disk%radius2_mean(ir, is) = disk%radius2_mean(ir, is) + wnum * rps2
               disk%e_rms(ir, is) = disk%e_rms(ir, is) + wmass * e2
               disk%inc_rms(ir, is) = disk%inc_rms(ir, is) + wmass * inc2
               disk%ntracer(ir, is) = disk%ntracer(ir, is) + 1
               if (lflow) then
                  disk%taus_mean(ir, is) = disk%taus_mean(ir, is) + wnum * taus
                  disk%vr_mean(ir, is) = disk%vr_mean(ir, is) + wnum * vr
                  disk%vz_mean(ir, is) = disk%vz_mean(ir, is) + wnum * vzs
                  disk%eta_mean(ir, is) = disk%eta_mean(ir, is) + wnum * deta
                  disk%z_mean(ir, is) = disk%z_mean(ir, is) + wnum * zabs
                  sum_vr2(ir, is) = sum_vr2(ir, is) + wnum * vr2
                  sum_vz2(ir, is) = sum_vz2(ir, is) + wnum * vz2
               end if
               call add_crossing(disk%cell(ir, is), i, frac)
            end do
         end do

         ! Group the memberships by cell (a counting sort, which keeps tracers in index order within each cell)
         associate(nc => nr * ns)
            disk%cell_start(:) = 0
            do k = 1, ncross
               disk%cell_start(cross_cell(k) + 1) = disk%cell_start(cross_cell(k) + 1) + 1
            end do
            disk%cell_start(1) = 1
            do c = 1, nc
               disk%cell_start(c + 1) = disk%cell_start(c + 1) + disk%cell_start(c)
            end do
            if (size(disk%member) < ncross) then
               deallocate(disk%member, disk%member_frac)
               allocate(disk%member(ncross), disk%member_frac(ncross))
            end if
            allocate(next(nc))
            next(:) = disk%cell_start(1:nc)
            do k = 1, ncross
               c = cross_cell(k)
               disk%member(next(c)) = cross_body(k)
               disk%member_frac(next(c)) = cross_frac(k)
               next(c) = next(c) + 1
            end do
            disk%nmember = ncross
         end associate

         if ((ir_max < ir_min) .or. (is_max < is_min)) return
         disk%ir_used_lo = ir_min
         disk%ir_used_hi = ir_max
         disk%is_used_lo = is_min
         disk%is_used_hi = is_max

         ! Convert accumulated sums to means, and derive the vertical structure, on the block of cells reached by tracers
         associate(lo => ir_min, hi => ir_max, slo => is_min, shi => is_max)
            where(disk%number(lo:hi, slo:shi) > 0.0_DP)
               disk%radius_mean(lo:hi, slo:shi) = disk%radius_mean(lo:hi, slo:shi) / disk%number(lo:hi, slo:shi)
               disk%radius2_mean(lo:hi, slo:shi) = disk%radius2_mean(lo:hi, slo:shi) / disk%number(lo:hi, slo:shi)
            end where
            where(disk%Gmass(lo:hi, slo:shi) > 0.0_DP)
               disk%e_rms(lo:hi, slo:shi) = sqrt(disk%e_rms(lo:hi, slo:shi) / disk%Gmass(lo:hi, slo:shi))
               disk%inc_rms(lo:hi, slo:shi) = sqrt(disk%inc_rms(lo:hi, slo:shi) / disk%Gmass(lo:hi, slo:shi))
            end where
            if (lflow) then
               where(disk%number(lo:hi, slo:shi) > 0.0_DP)
                  disk%taus_mean(lo:hi, slo:shi) = disk%taus_mean(lo:hi, slo:shi) / disk%number(lo:hi, slo:shi)
                  disk%vr_mean(lo:hi, slo:shi) = disk%vr_mean(lo:hi, slo:shi) / disk%number(lo:hi, slo:shi)
                  disk%vz_mean(lo:hi, slo:shi) = disk%vz_mean(lo:hi, slo:shi) / disk%number(lo:hi, slo:shi)
                  disk%eta_mean(lo:hi, slo:shi) = disk%eta_mean(lo:hi, slo:shi) / disk%number(lo:hi, slo:shi)
                  disk%z_mean(lo:hi, slo:shi) = disk%z_mean(lo:hi, slo:shi) / disk%number(lo:hi, slo:shi)
                  disk%vdisp(lo:hi, slo:shi) = sqrt((2 * max(sum_vr2(lo:hi, slo:shi) / disk%number(lo:hi, slo:shi) &
                                                            - disk%vr_mean(lo:hi, slo:shi)**2, 0.0_DP) &
                                                      + max(sum_vz2(lo:hi, slo:shi) / disk%number(lo:hi, slo:shi) &
                                                            - disk%vz_mean(lo:hi, slo:shi)**2, 0.0_DP)) / 3)
               end where
            end if
            do is = slo, shi
               where(disk%number(lo:hi, is) > 0.0_DP)
                  disk%scale_height(lo:hi, is) = max(disk%r_center(lo:hi) * disk%inc_rms(lo:hi, is) / sqrt(2.0_DP), &
                                                     H_FLOOR_FACTOR * disk%radius_mean(lo:hi, is))
               elsewhere
                  disk%scale_height(lo:hi, is) = 0.0_DP
               end where
               if (lflow) then
                  ! Cells that move with the gas: the scale height is the mean |z| (LIPAD's build_disk)
                  where((disk%number(lo:hi, is) > 0.0_DP) .and. (disk%taus_mean(lo:hi, is) <= disk%taus_cut))
                     disk%scale_height(lo:hi, is) = max(disk%z_mean(lo:hi, is), &
                                                        H_FLOOR_FACTOR * disk%radius_mean(lo:hi, is))
                  end where
               end if
               disk%n0(lo:hi, is) = lipad_kernel_midplane_number_density(disk%number(lo:hi, is), disk%area(lo:hi), &
                                                                         disk%scale_height(lo:hi, is))
            end do
         end associate
      end associate

      return

   contains

      subroutine add_crossing(c, i, frac)
         !! author: David A. Minton
         !!
         !! Appends a (cell, tracer, fraction) triple, doubling the buffers when full
         implicit none
         integer(I4B), intent(in) :: c, i
            !! Cell index in `disk%cell` and index of the tracer in `pl`
         real(DP),     intent(in) :: frac
            !! Fraction of the tracer's orbit that lies in the cell
         integer(I4B), dimension(:), allocatable :: itmp
         real(DP),     dimension(:), allocatable :: rtmp

         if (ncross == size(cross_cell)) then
            allocate(itmp(2 * ncross))
            itmp(1:ncross) = cross_cell(1:ncross)
            call move_alloc(itmp, cross_cell)
            allocate(itmp(2 * ncross))
            itmp(1:ncross) = cross_body(1:ncross)
            call move_alloc(itmp, cross_body)
            allocate(rtmp(2 * ncross))
            rtmp(1:ncross) = cross_frac(1:ncross)
            call move_alloc(rtmp, cross_frac)
         end if
         ncross = ncross + 1
         cross_cell(ncross) = c
         cross_body(ncross) = i
         cross_frac(ncross) = frac

         return
      end subroutine add_crossing


      pure function annulus_index(r) result(ir)
         !! author: David A. Minton
         !!
         !! Annulus index of r without discarding points off the grid: 0 below the inner edge, nbin_r + 1 above the outer
         !! edge. Used to find the range of annuli an orbit crosses, which may extend past the grid on either side.
         implicit none
         real(DP), intent(in) :: r
            !! Heliocentric distance
         integer(I4B)         :: ir
            !! Annulus index, extended by one on each side of the grid

         if (r < self%r_edge(0)) then
            ir = 0
         else if (r >= self%r_edge(self%nbin_r)) then
            ir = self%nbin_r + 1
         else
            ir = self%bin_r(r)
         end if

         return
      end function annulus_index

   end subroutine lipad_disk_build


   module subroutine lipad_disk_find_isolation(self, GMcb, c_h, nbin_iso)
      !! author: David A. Minton
      !!
      !! Applies the isolation criterion of Levison, Duncan & Thommes (2012, Section 2.1.3) to each cell of the field.
      !! Planetesimals are counted over nbin_iso annuli centered on each, of total width \( \delta a \). Working down from
      !! the largest size bin, each population adds \( N r_g \) to a running sum, where \( r_g = C_H r_H + 2 a u / v_c \) is
      !! the width of the zone each of its planetesimals controls (lipad_kernel_isolation_width), with u its radial velocity
      !! dispersion. A population is isolated if the sum, over it and all larger sizes, is less than \( \delta a \) (Eq. 12):
      !! its planetesimals, and those larger, are too far apart to cross orbits. Encounters within a population are limited
      !! to impact parameters larger than the mean spacing of its planetesimals less their radial excursions,
      !! \( b_{min} = \delta a / N - 2 a u / v_c \) (Eq. 13), whether or not it is isolated.
      !!
      !! Adapted from LIPAD routine build_disk (swift_lipadBC.f), with the radial velocity dispersion taken as
      !! \( u = e_{rms} v_c / \sqrt{2} \) from the orbit-averaged field rather than from the tracers' instantaneous radial
      !! velocities. LIPAD's special case of a region crossed by a single tracer, which is called isolated if the populations
      !! would fit in the whole grid, is not reproduced.
      implicit none
      ! Arguments
      class(lipad_disk), intent(inout) :: self
         !! LIPAD disk field object
      real(DP),          intent(in)    :: GMcb
         !! G * mass of the central body
      real(DP),          intent(in)    :: c_h
         !! Spacing coefficient, in mutual Hill radii (LIPAD_ISOLATION_CH)
      integer(I4B),      intent(in)    :: nbin_iso
         !! Number of annuli, centered on each, over which planetesimals are counted (LIPAD_ISOLATION_NBIN)
      ! Internals
      integer(I4B) :: ir, k, ncomb, iu1, iu2
      real(DP) :: rgn, dpo, nsum, vc, sigma_r, rg

      if ((self%ir_used_hi < self%ir_used_lo) .or. (self%is_used_hi < self%is_used_lo)) return
      ncomb = (nbin_iso - 1) / 2

      associate(lo => self%ir_used_lo, hi => self%ir_used_hi, slo => self%is_used_lo, shi => self%is_used_hi)
         do ir = lo, hi
            iu1 = max(ir - ncomb, lo)
            iu2 = min(ir + ncomb, hi)
            dpo = self%r_edge(iu2) - self%r_edge(iu1 - 1)
            vc = sqrt(GMcb / self%r_center(ir))
            rgn = 0.0_DP
            do k = shi, slo, -1
               if (self%number(ir, k) <= 0.0_DP) then
                  self%bmin_iso(ir, k) = 0.0_DP
                  self%liso(ir, k) = .false.
                  cycle
               end if
               nsum = sum(self%number(iu1:iu2, k))
               sigma_r = self%e_rms(ir, k) * vc / sqrt(2.0_DP)
               rg = lipad_kernel_isolation_width(self%r_center(ir), self%Gmass(ir, k) / self%number(ir, k), GMcb, &
                                                 sigma_r, vc, c_h)
               rgn = rgn + rg * nsum
               self%bmin_iso(ir, k) = lipad_kernel_isolation_bmin(dpo, nsum, self%r_center(ir), sigma_r, vc)
               self%liso(ir, k) = (rgn < dpo)
            end do
         end do
      end associate

      return
   end subroutine lipad_disk_find_isolation


   pure module function lipad_disk_coupled(self, ir, is) result(lcoupled)
      !! author: David A. Minton
      !!
      !! .true. if the planetesimals of a cell move with the gas: the last build found the mean flow (LIPAD_SHORT_TSTOP),
      !! the cell holds planetesimals, and their mean Stokes number is at most taus_cut (LIPAD's test
      !! tausm(iu,k) <= tauscut).
      implicit none
      ! Arguments
      class(lipad_disk), intent(in) :: self
         !! LIPAD disk field object
      integer(I4B),      intent(in) :: ir, is
         !! Annulus and size-bin indices
      ! Result
      logical                       :: lcoupled
         !! .true. if the planetesimals of the cell move with the gas

      lcoupled = .false.
      if (.not. self%lflow) return
      if ((ir < 1) .or. (ir > self%nbin_r) .or. (is < 1) .or. (is > self%nbin_s)) return
      if (self%number(ir, is) <= 0.0_DP) return
      lcoupled = (self%taus_mean(ir, is) <= self%taus_cut)

      return
   end function lipad_disk_coupled


   pure module function lipad_disk_bin_r(self, r) result(ir)
      !! author: David A. Minton
      !!
      !! Annulus index of a heliocentric distance, or 0 if the distance is outside the grid.
      implicit none
      ! Arguments
      class(lipad_disk), intent(in) :: self
         !! LIPAD disk field object
      real(DP),          intent(in) :: r
         !! Heliocentric distance
      ! Result
      integer(I4B)                  :: ir
         !! Annulus index, or 0 if r is outside the grid

      if ((self%nbin_r < 1) .or. (r < self%r_edge(0)) .or. (r >= self%r_edge(self%nbin_r))) then
         ir = 0
         return
      end if

      ir = int((log(r) - self%ln_r_min) * self%dlnr_inv) + 1
      ir = max(1, min(ir, self%nbin_r)) ! Guards against roundoff at the edges

      return
   end function lipad_disk_bin_r


   pure module function lipad_disk_bin_s(self, s) result(is)
      !! author: David A. Minton
      !!
      !! Size-bin index of a planetesimal radius. Radii below the grid map to the first bin and radii above it to the last,
      !! as in LIPAD (routine col_disk), which clamps the upper end of the size range.
      implicit none
      ! Arguments
      class(lipad_disk), intent(in) :: self
         !! LIPAD disk field object
      real(DP),          intent(in) :: s
         !! Planetesimal radius
      ! Result
      integer(I4B)                  :: is
         !! Size-bin index, clamped to 1:nbin_s

      if (s <= self%s_edge(0)) then
         is = 1
         return
      end if

      is = int((log(s) - self%ln_s_min) * self%dlns_inv) + 1
      is = max(1, min(is, self%nbin_s))

      return
   end function lipad_disk_bin_s

   pure module function lipad_disk_cell(self, ir, is) result(c)
      !! author: David A. Minton
      !!
      !! Index of the cell (ir, is) in the member lists: c = (is - 1) * nbin_r + ir.
      implicit none
      ! Arguments
      class(lipad_disk), intent(in) :: self
         !! LIPAD disk field object
      integer(I4B),      intent(in) :: ir, is
         !! Annulus and size-bin indices
      ! Result
      integer(I4B)                  :: c
         !! Cell index

      c = (is - 1) * self%nbin_r + ir

      return
   end function lipad_disk_cell

end submodule s_lipad_disk

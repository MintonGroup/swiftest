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
         write(*,*) "LIPAD: invalid disk field radial range ", lipad_param%rmin_disk, lipad_param%rmax_disk
         call base_util_exit(FAILURE)
      end if
      if ((lipad_param%radius_frag_min <= 0.0_DP) .or. (lipad_param%radius_ps_max <= lipad_param%radius_frag_min)) then
         write(*,*) "LIPAD: invalid planetesimal size range ", lipad_param%radius_frag_min, lipad_param%radius_ps_max
         call base_util_exit(FAILURE)
      end if
      if ((lipad_param%nbin_r < 1) .or. (lipad_param%nbin_s < 1)) then
         write(*,*) "LIPAD: the disk field needs at least one annulus and one size bin"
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
         self%r_center(:) = sqrt(self%r_edge(0:nr-1) * self%r_edge(1:nr))
         self%area(:) = PI * (self%r_edge(1:nr)**2 - self%r_edge(0:nr-1)**2)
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
         end if
      end associate
      self%ir_used_lo = 1
      self%ir_used_hi = 0
      self%is_used_lo = 1
      self%is_used_hi = 0

      return
   end subroutine lipad_disk_reset


   module subroutine lipad_disk_build(self, pl)
      !! author: David A. Minton
      !!
      !! Rebuilds the disk field from the current orbits of the tracers. Each tracer is spread over the annuli between its
      !! pericenter and apocenter, weighted by the fraction of its period spent in each, and accumulates the number, mass,
      !! size moments, and mean square eccentricity and inclination of the planetesimals it represents. The vertical scale
      !! height follows from the rms inclination, \( h = r\, i_{rms} / \sqrt{2} \), floored at the mean planetesimal radius
      !! as in LIPAD.
      !!
      !! This replaces LIPAD's instantaneous binning and per-cell history lists (routines build_disk and col_update) with an
      !! orbit-averaged estimate that depends only on the current state. Dust tracers do not contribute, since they take no
      !! part in collisions or stirring between tracers.
      !!
      !! The caller must update the tracer orbital elements (pl%xv2aei) before calling this method.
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
      ! Internals
      real(DP), parameter :: H_FLOOR_FACTOR = 1.0_DP
         !! Scale height floor in units of the mean planetesimal radius (LIPAD's default "zscale > this X radius")
      integer(I4B) :: i, ir, is, ir_lo, ir_hi, ir_min, ir_max, is_min, is_max
      real(DP)     :: frac, cdf_in, cdf_out, wnum, wmass, nps, rps, rps2, e2, inc2

      call self%reset()
      if (pl%nbody == 0) return

      ir_min = self%nbin_r + 1
      ir_max = 0
      is_min = self%nbin_s + 1
      is_max = 0
      associate(disk => self, nr => self%nbin_r, ns => self%nbin_s)
         do i = 1, pl%nbody
            if (pl%lipad_class(i) /= LIPAD_CLASS_TRACER) cycle
            if ((pl%a(i) <= 0.0_DP) .or. (pl%e(i) >= 1.0_DP)) cycle ! Unbound orbits are not part of the disk

            ! Range of annuli crossed by the orbit
            ir_lo = annulus_index(pl%a(i) * (1.0_DP - pl%e(i)))
            ir_hi = annulus_index(pl%a(i) * (1.0_DP + pl%e(i)))
            if ((ir_hi < 1) .or. (ir_lo > nr)) cycle
            ir_lo = max(ir_lo, 1)
            ir_hi = min(ir_hi, nr)
            ir_min = min(ir_min, ir_lo)
            ir_max = max(ir_max, ir_hi)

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
            is_min = min(is_min, is)
            is_max = max(is_max, is)

            ! The fraction of the orbit in each annulus is a difference of the radial CDF at its edges. Each edge is shared 
            ! by two neighboring annuli, so the CDF is evaluated once per edge
            cdf_in = lipad_kernel_orbit_radial_cdf(pl%a(i), pl%e(i), disk%r_edge(ir_lo-1))
            do ir = ir_lo, ir_hi
               cdf_out = lipad_kernel_orbit_radial_cdf(pl%a(i), pl%e(i), disk%r_edge(ir))
               frac = cdf_out - cdf_in
               cdf_in = cdf_out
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
            end do
         end do

         if ((ir_max < ir_min) .or. (is_max < is_min)) return
         disk%ir_used_lo = ir_min
         disk%ir_used_hi = ir_max
         disk%is_used_lo = is_min
         disk%is_used_hi = is_max

         ! Convert accumulated sums to means, and derive the vertical structure, on the block of cells reached by tracers
         associate(lo => ir_min, hi => ir_max, slo => is_min, shi => is_max)
            where(disk%number(lo:hi,slo:shi) > 0.0_DP)
               disk%radius_mean(lo:hi,slo:shi) = disk%radius_mean(lo:hi,slo:shi) / disk%number(lo:hi,slo:shi)
               disk%radius2_mean(lo:hi,slo:shi) = disk%radius2_mean(lo:hi,slo:shi) / disk%number(lo:hi,slo:shi)
            end where
            where(disk%Gmass(lo:hi,slo:shi) > 0.0_DP)
               disk%e_rms(lo:hi,slo:shi) = sqrt(disk%e_rms(lo:hi,slo:shi) / disk%Gmass(lo:hi,slo:shi))
               disk%inc_rms(lo:hi,slo:shi) = sqrt(disk%inc_rms(lo:hi,slo:shi) / disk%Gmass(lo:hi,slo:shi))
            end where
            do is = slo, shi
               where(disk%number(lo:hi, is) > 0.0_DP)
                  disk%scale_height(lo:hi, is) = max(disk%r_center(lo:hi) * disk%inc_rms(lo:hi, is) / sqrt(2.0_DP), &
                                                     H_FLOOR_FACTOR * disk%radius_mean(lo:hi, is))
               elsewhere
                  disk%scale_height(lo:hi, is) = 0.0_DP
               end where
               disk%n0(lo:hi, is) = lipad_kernel_midplane_number_density(disk%number(lo:hi, is), disk%area(lo:hi), &
                                                                         disk%scale_height(lo:hi, is))
            end do
         end associate
      end associate

      return

   contains

      pure function annulus_index(r) result(ir)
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

end submodule s_lipad_disk

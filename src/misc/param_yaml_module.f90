! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module param_yaml
   !! author: David A. Minton
   !!
   !! Reads a parameter file written in the Swiftest YAML profile and turns it into the "KEY value ..." lines of the
   !! classic parameter file, so that the parameter reader handles both formats alike.
   !!
   !! The profile is the subset of YAML that the Python frontend writes:
   !!
   !! - `key: value` pairs in a section, or in a group nested in it, each either an indented block or a flow mapping on
   !!   one line (`time: {tstop: 1.0, dt: 0.01}`). Every setting has one place, its path in `PARAM_YAML_PATHS`
   !!   (`physics.tides.model`); a setting that is not at its path is an error;
   !! - plain, single-quoted or double-quoted scalars, and flow sequences of scalars on one line (`seed: [1, 2, 3]`);
   !! - `#` comments and blank lines;
   !! - the `extensions` block. Each entry names an extension and switches it on, with its settings under it, without the
   !!   extension's prefix:
   !!
   !!       extensions:
   !!         ringmoons:
   !!           nbins: 256
   !!           conversions: true
   !!
   !!   Entry `foo` becomes the line `FOO YES` and its key `bar` the line `FOO_BAR value`. An entry may also be a
   !!   boolean (`foo: false`) or empty (`foo:` or `foo: {}`). These lines count as core keys, so that a misspelled
   !!   extension or setting stops the run.
   !!
   !! Anchors and aliases, tags, block sequences, block scalars, multi-line flow collections and multiple documents are
   !! refused with an error that names the line. The sections other than the core ones (`PARAM_YAML_CORE_SECTIONS`, the
   !! sections of swiftest/parameters.yaml) are blocks of the integrator extensions, one level deep, whose keys are passed
   !! on to them in upper case.
   !!
   !! The module also writes settings back in the same layout, for the run's log.
   use globals
   implicit none
   private
   public :: param_yaml_is_yaml, param_yaml_to_lines, param_yaml_from_line, param_yaml_write, param_yaml_path, &
             PARAM_YAML_CORE_SECTIONS

   character(len=*), parameter :: PARAM_YAML_CORE_SECTIONS(*) = [character(len=24) :: &
      "time", "input", "output", "units", "checks", "physics", "algorithms", "random", "external_perturbers", &
      "extensions", "swifter", "run_state", "retired"]
      !! The sections of the parameter schema; any other section is an extension's block

   integer(I4B), parameter :: PATHMAX = 96 !! The longest path of a setting, and the longest path and key together
   character(len=PATHMAX), parameter :: PARAM_YAML_PATHS(*) = [character(len=PATHMAX) :: &
      "track_energy_and_momentum                                  ENERGY", &
      "time.t0                                                    T0", &
      "time.tstart                                                TSTART", &
      "time.tstop                                                 TSTOP", &
      "time.dt                                                    DT", &
      "time.istep_out                                             ISTEP_OUT", &
      "time.nstep_out                                             NSTEP_OUT", &
      "time.dump_cadence                                          DUMP_CADENCE", &
      "time.dump_interval                                         DUMP_INTERVAL", &
      "input.in_type                                              IN_TYPE", &
      "input.in_form                                              IN_FORM", &
      "input.nc_in                                                NC_IN", &
      "input.cb_in                                                CB_IN", &
      "input.pl_in                                                PL_IN", &
      "input.tp_in                                                TP_IN", &
      "input.ring_file                                            RING_FILE", &
      "output.out_type                                            OUT_TYPE", &
      "output.out_form                                            OUT_FORM", &
      "output.bin_out                                             BIN_OUT", &
      "output.out_stat                                            OUT_STAT", &
      "output.restart                                             RESTART", &
      "output.encounter_save                                      ENCOUNTER_SAVE", &
      "units.mu2kg                                                MU2KG", &
      "units.du2m                                                 DU2M", &
      "units.tu2s                                                 TU2S", &
      "units.mu_name                                              MU_NAME", &
      "units.du_name                                              DU_NAME", &
      "units.tu_name                                              TU_NAME", &
      "checks.close                                               CHK_CLOSE", &
      "checks.plpl                                                CHK_PLPL", &
      "checks.rmin                                                CHK_RMIN", &
      "checks.rmax                                                CHK_RMAX", &
      "checks.eject                                               CHK_EJECT", &
      "checks.qmin                                                CHK_QMIN", &
      "checks.qmin_coord                                          CHK_QMIN_COORD", &
      "checks.qmin_range                                          CHK_QMIN_RANGE", &
      "physics.gr                                                 GR", &
      "physics.gmtiny                                             GMTINY", &
      "physics.extra_force                                        EXTRA_FORCE", &
      "physics.rotation.enabled                                   ROTATION", &
      "physics.rotation.rigid                                     RIGID_ROTATION", &
      "physics.shape_gravity_inner                                SHAPE_GRAVITY_INNER", &
      "physics.shape_gravity_outer                                SHAPE_GRAVITY_OUTER", &
      "physics.collisions.model                                   COLLISION_MODEL", &
      "physics.collisions.geometry                                COLLISION_GEOMETRY", &
      "physics.collisions.coefficient_of_restitution              COEFFICIENT_OF_RESTITUTION", &
      "physics.collisions.bounce_mass_ratio                       BOUNCE_MASS_RATIO", &
      "physics.collisions.fragments.min_gmass                     MIN_GMFRAG", &
      "physics.collisions.fragments.reduction                     NFRAG_REDUCTION", &
      "physics.collisions.fragments.max                           NFRAG_MAX", &
      "physics.collisions.fragments.reference_gmass               NFRAG_REF_GMASS", &
      "physics.tides.enabled                                      TIDES", &
      "physics.tides.model                                        TIDE_MODEL", &
      "physics.tides.pairs_file                                   TIDE_PAIRS_FILE", &
      "physics.radiation.enabled                                  RADIATION_ENABLED", &
      "physics.radiation.shadow_min_radius                        RADIATION_SHADOW_MIN_RADIUS", &
      "physics.radiation.sphere_bodies.poynting-robertson.enabled RADIATION", &
      "physics.radiation.sphere_bodies.yarkovsky.enabled          YARKOVSKY", &
      "physics.radiation.sphere_bodies.yarkovsky.model            YARKOVSKY_MODEL", &
      "physics.radiation.sphere_bodies.yarkovsky.rho_cp           YARKOVSKY_RHO_CP", &
      "physics.radiation.sphere_bodies.yarkovsky.nlayer           YARKOVSKY_NLAYER", &
      "physics.radiation.sphere_bodies.yorp.enabled               YORP", &
      "physics.radiation.sphere_bodies.yorp.file                  YORP_FILE", &
      "physics.radiation.sphere_bodies.byorp.enabled              BYORP", &
      "physics.radiation.sphere_bodies.byorp.file                 BYORP_FILE", &
      "physics.radiation.mesh_bodies.enabled                      FACET_RADIATION", &
      "physics.radiation.mesh_bodies.self_interaction             FACET_SELF_INTERACTION", &
      "physics.radiation.mesh_bodies.view_rays                    FACET_VIEW_RAYS", &
      "physics.radiation.mesh_bodies.mutual_heating               FACET_MUTUAL_HEATING", &
      "physics.tp_damping.tau_e                                   TP_DAMPING_TAU_E", &
      "physics.tp_damping.tau_i                                   TP_DAMPING_TAU_I", &
      "physics.tp_damping.nbin                                    TP_DAMPING_NBIN", &
      "physics.tp_damping.rmin                                    TP_DAMPING_RMIN", &
      "physics.tp_damping.rmax                                    TP_DAMPING_RMAX", &
      "physics.tp_damping.plane_steps                             TP_DAMPING_PLANE_STEPS", &
      "algorithms.interaction_loops                               INTERACTION_LOOPS", &
      "algorithms.encounter_check                                 ENCOUNTER_CHECK", &
      "algorithms.encounter_check_plpl                            ENCOUNTER_CHECK_PLPL", &
      "algorithms.encounter_check_pltp                            ENCOUNTER_CHECK_PLTP", &
      "algorithms.integrator                                      INTEGRATOR", &
      "algorithms.composition                                     COMPOSITION", &
      "algorithms.ias15_epsilon                                   IAS15_EPSILON", &
      "algorithms.coarray                                         COARRAY", &
      "random.seed                                                SEED", &
      "external_perturbers.dir                                    EXT_PERT_DIR", &
      "external_perturbers.integrator                             EXT_PERT_INTEGRATOR", &
      "external_perturbers.host_id                                EXT_PERT_HOST_ID", &
      "external_perturbers.nsub                                   EXT_PERT_NSUB", &
      "external_perturbers.direct                                 EXT_PERT_DIRECT", &
      "external_perturbers.interp                                 EXT_PERT_INTERP", &
      "extensions.ringmoons                                       RINGMOONS", &
      "extensions.ringmoons.conversions                           RINGMOONS_CONVERSIONS", &
      "extensions.ringmoons.nbins                                 RINGMOONS_NBINS", &
      "extensions.ringmoons.r_inner                               RINGMOONS_R_INNER", &
      "extensions.ringmoons.r_outer                               RINGMOONS_R_OUTER", &
      "extensions.ringmoons.particle_radius                       RINGMOONS_PARTICLE_RADIUS", &
      "extensions.ringmoons.particle_density                      RINGMOONS_PARTICLE_DENSITY", &
      "extensions.ringmoons.yarkovsky_schach                      YARKOVSKY_SCHACH", &
      "extensions.ringmoons.albedo                                RINGMOONS_ALBEDO", &
      "extensions.ringmoons.emissivity                            RINGMOONS_EMISSIVITY", &
      "extensions.ringmoons.rot_k                                 RINGMOONS_ROT_K", &
      "extensions.ringmoons.gamma                                 RINGMOONS_GAMMA", &
      "swifter.big_discard                                        BIG_DISCARD", &
      "swifter.rhill_present                                      RHILL_PRESENT", &
      "run_state.firstkick                                        FIRSTKICK", &
      "run_state.firstenergy                                      FIRSTENERGY", &
      "run_state.eorbit_orig                                      EORBIT_ORIG", &
      "run_state.gmtot_orig                                       GMTOT_ORIG", &
      "run_state.ltot_orig                                        LTOT_ORIG", &
      "run_state.lorbit_orig                                      LORBIT_ORIG", &
      "run_state.lrot_orig                                        LROT_ORIG", &
      "run_state.lescape                                          LESCAPE", &
      "run_state.gmescape                                         GMESCAPE", &
      "run_state.ecollisions                                      ECOLLISIONS", &
      "run_state.euntracked                                       EUNTRACKED", &
      "retired.nplmax                                             NPLMAX", &
      "retired.ntpmax                                             NTPMAX", &
      "retired.spin_precession                                    SPIN_PRECESSION"]
      !! The path of each setting in the file and its parameter key: the `path` and `key` of the entries of
      !! swiftest/parameters.yaml, in the same order (a test compares them)

   integer(I4B), parameter :: LINEMAX = 4096 !! The longest line read

contains

   pure function param_yaml_is_yaml(filename) result(lyaml)
      !! author: David A. Minton
      !!
      !! Whether a parameter file is in the YAML profile, from its extension (.yaml or .yml, in any case).
      implicit none
      ! Arguments
      character(len=*), intent(in) :: filename !! The parameter file name
      ! Result
      logical :: lyaml !! True for a YAML parameter file
      ! Internals
      character(len=:), allocatable :: name
      integer(I4B) :: n

      name = to_lower(trim(adjustl(filename)))
      n = len(name)
      lyaml = .false.
      if (n >= 5) lyaml = name(n-4:n) == ".yaml"
      if (n >= 4 .and. .not. lyaml) lyaml = name(n-3:n) == ".yml"
   end function param_yaml_is_yaml


   subroutine param_yaml_to_lines(filename, lines, lcore, ierr, errmsg, paths, values)
      !! author: David A. Minton
      !!
      !! Read a YAML parameter file into classic parameter lines, one per key: "KEY value", with the values of a flow
      !! sequence separated by spaces (a SEED is preceded by its count) and booleans as YES or NO. A key whose value is
      !! null or an empty string is left out.
      implicit none
      ! Arguments
      character(len=*),                   intent(in)  :: filename !! The YAML parameter file
      character(len=STRMAX), allocatable, intent(out) :: lines(:) !! The parameter lines
      logical,               allocatable, intent(out) :: lcore(:) !! Whether each key is a core key (not an extension's)
      integer(I4B),                       intent(out) :: ierr     !! 0 on success
      character(len=*),                   intent(out) :: errmsg   !! What went wrong, naming the line
      character(len=STRMAX),  allocatable, intent(out), optional :: paths(:)  !! The path of each key
      character(len=STRMAX),  allocatable, intent(out), optional :: values(:) !! The value of each key as written
      ! Internals
      integer(I4B), parameter :: MAXDEPTH = 16 !! The deepest nesting followed
      character(len=PATHMAX) :: group(MAXDEPTH) !! The path of each open group, the section first
      integer(I4B) :: group_indent(MAXDEPTH)    !! The indentation of each open group's entries, -1 until the first
      integer(I4B) :: ngroup                    !! The number of open groups
      character(len=LINEMAX) :: buffer
      character(len=:), allocatable :: text, key, value, section, ext_name, prefix
      integer(I4B) :: unit, iostat, lineno, indent, child_indent, ext_indent
      logical :: lsection_core, lnested

      ierr = 0
      errmsg = ""
      allocate(lines(0), lcore(0))
      if (present(paths)) allocate(paths(0))
      if (present(values)) allocate(values(0))
      ngroup = 0
      section = ""
      lsection_core = .true.
      child_indent = -1
      ext_name = ""
      ext_indent = -1
      prefix = ""

      open(newunit = unit, file = filename, status = 'old', action = 'read', iostat = iostat)
      if (iostat /= 0) then
         ierr = 1
         errmsg = "Cannot open the parameter file " // trim(filename)
         return
      end if

      lineno = 0
      do
         read(unit, '(A)', iostat = iostat) buffer
         if (iostat /= 0) exit
         lineno = lineno + 1
         text = strip_comment(buffer)
         if (len_trim(text) == 0) cycle
         if (index(text, achar(9)) > 0) then
            call fail("tabs are not allowed")
            exit
         end if
         indent = verify(text, " ") - 1
         text = trim(text(indent+1:))
         if (text == "---" .or. text == "..." .or. text(1:1) == "-" .or. text(1:1) == "?" .or. text(1:1) == "%") then
            call fail("only key: value pairs are allowed (no documents, block sequences or directives)")
            exit
         end if
         call split_pair(text, key, value)
         if (ierr /= 0) exit
         if (len(key) == 0) then
            call fail("expected key: value")
            exit
         end if

         if (indent == 0) then
            ext_name = ""
            prefix = ""
            if ((to_lower(key) == "extensions") .and. (len(value) > 0)) then
               call fail("write the extensions block as an indented block, one extension per line")
               exit
            end if
            ngroup = 0
            section = to_lower(key)
            lsection_core = any(PARAM_YAML_CORE_SECTIONS == section)
            child_indent = -1
            if (len(key_at(section)) > 0) then ! A setting at the top of the file
               call add_setting(section, value)
               section = ""
            else if (len(value) == 0) then ! A section, whose entries follow indented
               if (lsection_core .and. (section /= "extensions")) call open_group(section)
            else if (value(1:1) == "{") then ! A section as a flow mapping
               call add_flow_mapping(value, section)
               section = ""
            else
               call fail(misplaced(section))
            end if
            if (ierr /= 0) exit
         else if (section == "extensions") then
            call add_extension_line()
            if (ierr /= 0) exit
         else if (ngroup > 0) then
            call add_core_line()
            if (ierr /= 0) exit
         else
            if (len(section) == 0) then
               call fail("an indented key must belong to a section")
               exit
            end if
            if (child_indent < 0) child_indent = indent
            if (indent /= child_indent) then
               call fail("entries of an extension's block must all have the same indentation, one level deep")
               exit
            end if
            ! Fortran may evaluate both operands of .or., so value(1:1) is read only when value has a character
            lnested = (len(value) == 0)
            if (.not. lnested) lnested = (value(1:1) == "{")
            if (lnested) then
               call fail("an extension's block nests only one level deep")
               exit
            end if
            call add(key, value, section // "." // to_lower(key))
            if (ierr /= 0) exit
         end if
      end do
      close(unit)

      return

   contains

      subroutine open_group(path)
         !! Open a section or a group nested in it, whose entries follow, more deeply indented.
         implicit none
         character(len=*), intent(in) :: path !! Its path

         if (ngroup == MAXDEPTH) then
            call fail("groups nest too deeply")
            return
         end if
         ngroup = ngroup + 1
         group(ngroup) = path
         group_indent(ngroup) = -1
      end subroutine open_group


      subroutine add_core_line()
         !! One line of a core section: a setting, or the start of a group of settings.
         implicit none
         character(len=:), allocatable :: path

         ! Close the groups that this line is no longer in
         do while (ngroup > 1)
            if (group_indent(ngroup) >= 0) then
               if (indent >= group_indent(ngroup)) exit
            else if (indent > group_indent(ngroup-1)) then
               exit
            end if
            ngroup = ngroup - 1
         end do
         if (group_indent(ngroup) < 0) group_indent(ngroup) = indent
         if (indent /= group_indent(ngroup)) then
            call fail("the entries of " // trim(group(ngroup)) // " must all have the same indentation")
            return
         end if
         path = trim(group(ngroup)) // "." // to_lower(key)
         if (is_group(path)) then
            if (len(value) == 0) then
               call open_group(path)
            else if (value(1:1) == "{") then
               call add_flow_mapping(value, path)
            else
               call fail(path // " is a group of settings, indented under it")
            end if
         else
            call add_setting(path, value)
         end if
      end subroutine add_core_line


      subroutine add_setting(path, raw)
         !! Add the setting at a path of a core section.
         implicit none
         character(len=*), intent(in) :: path !! Its path
         character(len=*), intent(in) :: raw  !! Its value, as written; empty for null
         character(len=:), allocatable :: name

         name = key_at(path)
         if (len(name) == 0) then
            call fail(misplaced(path))
            return
         end if
         if (len(raw) == 0) return
         if (raw(1:1) == "{") then
            call fail(path // " takes a value, not a group of settings")
            return
         end if
         call add(name, raw, path)
      end subroutine add_setting


      subroutine add_extension_line()
         !! One line of the extensions block: an extension's entry, or one of its settings.
         implicit none
         logical :: lflag

         if (child_indent < 0) child_indent = indent
         if (indent == child_indent) then
            ! An extension: it is switched on, unless it is given as false
            ext_name = ""
            prefix = ""
            ext_indent = -1
            if (len(value) == 0) then
               ext_name = to_lower(key)
               call add(key, "true", "extensions." // to_lower(key))
            else if (value(1:1) == "{") then
               call add(key, "true", "extensions." // to_lower(key))
               prefix = to_upper(key) // "_"
               call add_flow_mapping(value, "extensions." // to_lower(key))
               prefix = ""
            else
               lflag = any(to_lower(value) == [character(len=5) :: "true", "false", "yes", "no"])
               if (.not. lflag) then
                  call fail("an extension is given its settings indented under it, or as true or false")
                  return
               end if
               call add(key, value, "extensions." // to_lower(key))
            end if
         else if (indent > child_indent) then
            ! A setting of the extension above it
            if (len(ext_name) == 0) then
               call fail("a setting must be indented under the extension it belongs to")
               return
            end if
            if (ext_indent < 0) ext_indent = indent
            if (indent /= ext_indent) then
               call fail("the settings of an extension must all have the same indentation")
               return
            end if
            lnested = (len(value) == 0)
            if (.not. lnested) lnested = (value(1:1) == "{")
            if (lnested) then
               call fail("the settings of an extension do not nest")
               return
            end if
            prefix = to_upper(ext_name) // "_"
            call add(key, value, "extensions." // ext_name // "." // to_lower(key))
            prefix = ""
         else
            call fail("entries of the extensions block must all have the same indentation")
         end if
      end subroutine add_extension_line


      subroutine fail(reason)
         !! Record an error at the current line.
         implicit none
         character(len=*), intent(in) :: reason !! What is wrong
         ierr = 1
         write(errmsg, '(A,":",I0,": ",A)') trim(filename), lineno, reason
      end subroutine fail


      subroutine add(name, raw, path)
         !! Add one key and its value as a parameter line.
         implicit none
         character(len=*), intent(in) :: name !! The key
         character(len=*), intent(in) :: raw  !! Its value, as written
         character(len=*), intent(in) :: path !! Its path in the file
         character(len=:), allocatable :: converted, upper_name
         character(len=STRMAX) :: padded
         character(len=STRMAX) :: padded_path
         integer(I4B) :: nitems
         logical :: lskip

         ! An extension's setting has its prefix, unless the schema gives its path another key
         upper_name = key_at(path)
         if (len(upper_name) == 0) upper_name = prefix // to_upper(name)
         call convert_value(raw, converted, nitems, lskip)
         if (ierr /= 0 .or. lskip) return
         if (upper_name == "SEED") then
            if (nitems == 0) return
            converted = int_to_str(nitems) // " " // converted
         end if
         if (len(upper_name) + 1 + len(converted) > STRMAX) then
            call fail("the value of " // name // " is too long")
            return
         end if
         ! Padded through a fixed-length variable: gfortran's -fcheck=bounds wrongly rejects an array constructor with a
         ! type-spec whose items are shorter than it
         padded = upper_name // " " // converted
         lines = [lines, padded]
         lcore = [lcore, lsection_core]
         if (present(paths)) then
            padded_path = path
            paths = [paths, padded_path]
         end if
         if (present(values)) then
            padded = raw
            if (converted == "YES") padded = "true"
            if (converted == "NO") padded = "false"
            values = [values, padded]
         end if
      end subroutine add


      recursive subroutine add_flow_mapping(raw, path)
         !! Add the entries of a flow mapping, `{key: value, ...}`, on one line.
         implicit none
         character(len=*), intent(in) :: raw  !! The mapping, with its braces
         character(len=*), intent(in) :: path !! The path of the section, group or extension it belongs to
         character(len=:), allocatable :: inner, item, item_key, item_value, item_path
         integer(I4B) :: first, last

         if (raw(len(raw):len(raw)) /= "}") then
            call fail("a flow mapping must close on the same line")
            return
         end if
         inner = raw(2:len(raw)-1)
         first = 1
         do while (first <= len(inner))
            last = next_comma(inner, first)
            item = trim(adjustl(inner(first:last-1)))
            first = last + 1
            if (len(item) == 0) cycle
            call split_pair(item, item_key, item_value)
            if (ierr /= 0) return
            if (len(item_key) == 0 .or. len(item_value) == 0) then
               call fail("expected key: value inside the flow mapping")
               return
            end if
            item_path = path // "." // to_lower(item_key)
            if (path == "extensions") then
               call fail("write the extensions block as an indented block, one extension per line")
            else if (lsection_core .and. (index(path, "extensions.") /= 1)) then
               if (is_group(item_path)) then
                  if (item_value(1:1) == "{") then
                     call add_flow_mapping(item_value, item_path)
                  else
                     call fail(item_path // " is a group of settings, indented under it")
                  end if
               else
                  call add_setting(item_path, item_value)
               end if
            else if (item_value(1:1) == "{") then
               call fail("the settings of an extension do not nest")
            else
               call add(item_key, item_value, item_path)
            end if
            if (ierr /= 0) return
         end do
      end subroutine add_flow_mapping


      subroutine split_pair(pair, pair_key, pair_value)
         !! Split `key: value` at the first colon outside quotes that is followed by a space or ends the text.
         implicit none
         character(len=*),              intent(in)  :: pair       !! The text
         character(len=:), allocatable, intent(out) :: pair_key   !! The key; empty if there is no colon
         character(len=:), allocatable, intent(out) :: pair_value !! The value, trimmed; empty if none
         integer(I4B) :: i
         character :: quote

         pair_key = ""
         pair_value = ""
         quote = " "
         do i = 1, len(pair)
            if (quote /= " ") then
               if (pair(i:i) == quote) quote = " "
               cycle
            end if
            select case (pair(i:i))
            case ('"', "'")
               quote = pair(i:i)
            case ("[", "{")
               exit ! A key never holds a collection
            case (":")
               if (i == len(pair)) then
                  pair_key = trim(pair(1:i-1))
               else if (pair(i+1:i+1) == " ") then
                  pair_key = trim(pair(1:i-1))
                  pair_value = trim(adjustl(pair(i+1:)))
               end if
               if (len(pair_key) > 0) exit
            end select
         end do
         if (len(pair_key) > 0) then
            if (verify(to_lower(pair_key), "abcdefghijklmnopqrstuvwxyz0123456789_-") /= 0) then
               call fail("a key is a plain name of letters, digits, underscores and hyphens: " // pair_key)
               return
            end if
         end if
         if (len(pair_value) > 0) then
            if (scan(pair_value(1:1), "&*!|>") > 0) then
               call fail("anchors, aliases, tags and block scalars are not allowed")
               return
            end if
         end if
      end subroutine split_pair


      subroutine convert_value(raw, converted, nitems, lskip)
         !! Convert a value as written to the text of a parameter line.
         implicit none
         character(len=*),              intent(in)  :: raw       !! The value, as written
         character(len=:), allocatable, intent(out) :: converted !! The parameter line's text
         integer(I4B),                  intent(out) :: nitems    !! The number of items of a sequence (1 for a scalar)
         logical,                       intent(out) :: lskip     !! True if the key is left out (null or empty)
         character(len=:), allocatable :: inner, item, scalar
         integer(I4B) :: first, last
         logical :: lnull

         converted = ""
         nitems = 0
         lskip = .false.
         if (raw(1:1) == "[") then
            if (raw(len(raw):len(raw)) /= "]") then
               call fail("a flow sequence must close on the same line")
               return
            end if
            inner = raw(2:len(raw)-1)
            first = 1
            do while (first <= len(inner))
               last = next_comma(inner, first)
               item = trim(adjustl(inner(first:last-1)))
               first = last + 1
               if (len(item) == 0) cycle
               if (scan(item(1:1), "[{") > 0) then
                  call fail("flow sequences hold only scalars")
                  return
               end if
               call convert_scalar(item, scalar, lnull)
               if (ierr /= 0) return
               if (lnull .or. len(scalar) == 0) then
                  call fail("a flow sequence must not hold null or empty values")
                  return
               end if
               if (nitems > 0) converted = converted // " "
               converted = converted // scalar
               nitems = nitems + 1
            end do
            lskip = nitems == 0
         else
            call convert_scalar(raw, converted, lnull)
            nitems = 1
            lskip = lnull .or. len(converted) == 0
         end if
      end subroutine convert_value


      subroutine convert_scalar(raw, scalar, lnull)
         !! Convert a scalar: unquote a quoted one, and turn true, false and null into YES, NO and nothing.
         implicit none
         character(len=*),              intent(in)  :: raw    !! The scalar, as written
         character(len=:), allocatable, intent(out) :: scalar !! Its text
         logical,                       intent(out) :: lnull  !! True for null
         integer(I4B) :: i, n
         character :: quote

         lnull = .false.
         n = len(raw)
         quote = raw(1:1)
         if (quote == '"' .or. quote == "'") then
            if (n < 2 .or. raw(n:n) /= quote) then
               call fail("a quoted value must close on the same line")
               scalar = ""
               return
            end if
            scalar = ""
            i = 2
            do while (i <= n - 1)
               if (quote == "'" .and. raw(i:i) == "'" .and. i + 1 <= n - 1) then
                  if (raw(i+1:i+1) == "'") i = i + 1 ! '' is a quote inside single quotes
               else if (quote == '"' .and. raw(i:i) == achar(92) .and. i + 1 <= n - 1) then
                  i = i + 1 ! \" and \\ inside double quotes
               end if
               scalar = scalar // raw(i:i)
               i = i + 1
            end do
            return
         end if
         select case (to_lower(raw))
         case ("true")
            scalar = "YES"
         case ("false")
            scalar = "NO"
         case ("null", "~")
            scalar = ""
            lnull = .true.
         case default
            scalar = raw
         end select
      end subroutine convert_scalar

   end subroutine param_yaml_to_lines


   pure function key_at(path) result(key)
      !! The parameter key of the setting at a path, or nothing if there is none.
      implicit none
      character(len=*), intent(in) :: path !! The path
      character(len=:), allocatable :: key !! The key
      integer(I4B) :: i

      key = ""
      do i = 1, size(PARAM_YAML_PATHS)
         if (index(PARAM_YAML_PATHS(i), path // " ") == 1) then
            key = trim(adjustl(PARAM_YAML_PATHS(i)(len(path)+1:)))
            return
         end if
      end do
   end function key_at


   pure function rank_of(path) result(rank)
      !! Where a path comes in the order of the parameter schema. The settings of an extension that are not in the schema
      !! come after the others of `extensions`, and the unknown ones last.
      implicit none
      character(len=*), intent(in) :: path !! The path
      integer(I4B) :: rank !! Its place
      integer(I4B) :: i

      do rank = 1, size(PARAM_YAML_PATHS)
         if (index(PARAM_YAML_PATHS(rank), trim(path) // " ") == 1) return
      end do
      if (index(path, "extensions.") /= 1) return
      do i = size(PARAM_YAML_PATHS), 1, -1
         if (index(PARAM_YAML_PATHS(i), "extensions.") == 1) then
            rank = i
            return
         end if
      end do
   end function rank_of


   pure function param_yaml_path(key) result(path)
      !! The path of a core setting with a parameter key in either case, or nothing for one the schema does not have or that
      !! belongs to an extension.
      implicit none
      character(len=*), intent(in) :: key !! The key
      character(len=:), allocatable :: path !! The path

      path = path_of(to_upper(key))
      if (index(path, "extensions.") == 1) path = ""
   end function param_yaml_path


   pure function path_of(key) result(path)
      !! The path of the setting with a parameter key, or nothing if the schema does not have it.
      implicit none
      character(len=*), intent(in) :: key !! The key, in upper case
      character(len=:), allocatable :: path !! The path
      integer(I4B) :: i, n

      path = ""
      do i = 1, size(PARAM_YAML_PATHS)
         n = index(PARAM_YAML_PATHS(i), " ")
         if (adjustl(PARAM_YAML_PATHS(i)(n:)) == key) then
            path = PARAM_YAML_PATHS(i)(1:n-1)
            return
         end if
      end do
   end function path_of


   pure function is_group(path) result(lgroup)
      !! Whether a path is a group that holds settings.
      implicit none
      character(len=*), intent(in) :: path !! The path
      logical :: lgroup !! True for a group
      integer(I4B) :: i

      lgroup = .false.
      do i = 1, size(PARAM_YAML_PATHS)
         lgroup = index(PARAM_YAML_PATHS(i), path // ".") == 1
         if (lgroup) return
      end do
   end function is_group


   pure function misplaced(path) result(text)
      !! What is wrong with a path that is not a setting, with the right one if its name tells it.
      implicit none
      character(len=*), intent(in) :: path !! The path
      character(len=:), allocatable :: text !! The message
      character(len=:), allocatable :: now

      now = path_of(to_upper(path(index(path, ".", back=.true.)+1:)))
      text = "unknown setting " // path
      if (len(now) > 0) text = text // ": it is now " // now // ". Run `swiftest-migrate --param` on the file to convert " // &
         "one written by an earlier development version"
   end function misplaced


   subroutine param_yaml_from_line(line, path, value)
      !! author: David A. Minton
      !!
      !! The path and the YAML value of a line of the classic parameter file, "KEY value ...".
      implicit none
      ! Arguments
      character(len=*),              intent(in)  :: line  !! The line
      character(len=:), allocatable, intent(out) :: path  !! The setting's path; under `extra` if the schema does not have it
      character(len=:), allocatable, intent(out) :: value !! Its value as YAML
      ! Internals
      character(len=:), allocatable :: key, rest
      integer(I4B) :: n, first, nitems

      rest = trim(adjustl(line))
      n = index(rest // " ", " ")
      key = to_upper(rest(1:n-1))
      rest = trim(adjustl(rest(min(n, len(rest)+1):)))
      path = path_of(key)
      if (len(path) == 0) path = "extra." // to_lower(key)
      if (key == "SEED") rest = trim(adjustl(rest(index(rest // " ", " "):))) ! Without its count
      select case (key)
      case ("SEED", "CHK_QMIN_RANGE", "EXT_PERT_DIRECT")
         value = "["
         nitems = 0
         first = 1
         do while (first <= len(rest))
            n = index(rest(first:) // " ", " ")
            if (rest(first:first) == "!") exit ! A comment
            if (n > 1) then
               if (nitems > 0) value = value // ", "
               value = value // rest(first:first+n-2)
               nitems = nitems + 1
            end if
            first = first + n
         end do
         value = value // "]"
      case ("MU_NAME", "DU_NAME", "TU_NAME") ! Quoted, as "y" for a year would read as a boolean
         value = '"' // rest // '"'
      case default
         value = rest(1:index(rest // " ", " ")-1)
         select case (to_upper(value))
         case ("YES", "Y", "T", "TRUE", ".TRUE.")
            value = "true"
         case ("NO", "N", "F", "FALSE", ".FALSE.")
            value = "false"
         end select
      end select
   end subroutine param_yaml_from_line


   subroutine param_yaml_write(unit, paths, values)
      !! author: David A. Minton
      !!
      !! Write settings as nested YAML, in the order of the parameter schema.
      implicit none
      ! Arguments
      integer(I4B),     intent(in) :: unit      !! The unit to write to
      character(len=*), intent(in) :: paths(:)  !! The path of each setting
      character(len=*), intent(in) :: values(:) !! The value of each setting as YAML
      ! Internals
      integer(I4B) :: i, j, k, first, last, depth
      integer(I4B), allocatable :: order(:), rank(:)
      character(len=:), allocatable :: path, previous

      allocate(order(size(paths)), rank(size(paths)))
      do i = 1, size(paths)
         rank(i) = rank_of(trim(paths(i)))
         ! Insertion sort, which keeps settings of the same rank in the order of the file
         j = i
         do while (j > 1)
            if (rank(order(j-1)) <= rank(i)) exit
            order(j) = order(j-1)
            j = j - 1
         end do
         order(j) = i
      end do

      previous = ""
      do i = 1, size(paths)
         k = order(i)
         path = trim(paths(k))
         ! Name the groups of this setting that the one before was not in
         depth = 0
         first = 1
         do
            last = index(path(first:), ".")
            if (last == 0) exit
            last = first + last - 1
            if (index(previous, path(1:last)) /= 1) write(unit, '(A)') repeat("  ", depth) // path(first:last-1) // ":"
            depth = depth + 1
            first = last + 1
         end do
         if ((index(path, "extensions.") == 1) .and. (depth == 1)) then
            ! An extension that is on: the name of the group of its settings, if it has any
            if (any(index(paths, path // ".") == 1)) then
               write(unit, '(A)') repeat("  ", depth) // path(first:) // ":"
               previous = path // "."
               cycle
            end if
            write(unit, '(A)') repeat("  ", depth) // path(first:) // ": {}"
         else
            write(unit, '(A)') repeat("  ", depth) // path(first:) // ": " // trim(values(k))
         end if
         previous = path
      end do
   end subroutine param_yaml_write


   pure function strip_comment(line) result(text)
      !! The line without a trailing comment: a # at its start or after a space, outside quotes.
      implicit none
      character(len=*), intent(in) :: line !! The line as read
      character(len=:), allocatable :: text !! The line without its comment, right-trimmed
      integer(I4B) :: i
      character :: quote

      quote = " "
      text = trim(line)
      do i = 1, len(text)
         if (quote /= " ") then
            if (text(i:i) == quote) quote = " "
            cycle
         end if
         if (text(i:i) == '"' .or. text(i:i) == "'") then
            if (i == 1) then
               quote = text(i:i)
            else if (scan(text(i-1:i-1), " :[{,") > 0) then
               quote = text(i:i)
            end if
         else if (text(i:i) == "#") then
            if (i == 1) then
               text = ""
               return
            else if (text(i-1:i-1) == " ") then
               text = trim(text(1:i-1))
               return
            end if
         end if
      end do
   end function strip_comment


   pure function next_comma(text, first) result(pos)
      !! The position of the next comma at or after `first` outside quotes and brackets, or one past the end.
      implicit none
      character(len=*), intent(in) :: text  !! The text
      integer(I4B),     intent(in) :: first !! Where to start
      integer(I4B) :: pos !! The comma's position
      integer(I4B) :: depth
      character :: quote

      depth = 0
      quote = " "
      do pos = first, len(text)
         if (quote /= " ") then
            if (text(pos:pos) == quote) quote = " "
            cycle
         end if
         select case (text(pos:pos))
         case ('"', "'")
            quote = text(pos:pos)
         case ("[", "{")
            depth = depth + 1
         case ("]", "}")
            depth = depth - 1
         case (",")
            if (depth == 0) return
         end select
      end do
      pos = len(text) + 1
   end function next_comma


   pure function to_lower(text) result(lower)
      !! The text in lower case (ASCII).
      implicit none
      character(len=*), intent(in) :: text  !! The text
      character(len=len(text)) :: lower !! In lower case
      integer(I4B) :: i, c

      lower = text
      do i = 1, len(text)
         c = iachar(text(i:i))
         if (c >= iachar("A") .and. c <= iachar("Z")) lower(i:i) = achar(c + 32)
      end do
   end function to_lower


   pure function to_upper(text) result(upper)
      !! The text in upper case (ASCII).
      implicit none
      character(len=*), intent(in) :: text  !! The text
      character(len=len(text)) :: upper !! In upper case
      integer(I4B) :: i, c

      upper = text
      do i = 1, len(text)
         c = iachar(text(i:i))
         if (c >= iachar("a") .and. c <= iachar("z")) upper(i:i) = achar(c - 32)
      end do
   end function to_upper


   pure function int_to_str(n) result(text)
      !! An integer as text.
      implicit none
      integer(I4B), intent(in) :: n !! The integer
      character(len=:), allocatable :: text !! As text
      character(len=24) :: buffer

      write(buffer, '(I0)') n
      text = trim(buffer)
   end function int_to_str

end module param_yaml

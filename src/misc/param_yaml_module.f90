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
   !! - `key: value` pairs at the top level, and mappings one level deep under a section name, either as an indented
   !!   block or as a flow mapping on one line (`time: {tstop: 1.0, dt: 0.01}`);
   !! - plain, single-quoted or double-quoted scalars, and flow sequences of scalars on one line (`seed: [1, 2, 3]`);
   !! - `#` comments and blank lines;
   !! - the `extensions` block, the one place where mappings nest two levels deep. Each entry names an extension and
   !!   switches it on, with its settings under it, without the extension's prefix:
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
   !! refused with an error that names the line. A key is the parameter file key in lower case; it is upper-cased here.
   !! The sections other than the core ones (`CORE_SECTIONS`, the sections of swiftest/parameters.yaml) are blocks of
   !! the integrator extensions, whose keys are passed on to them.
   use globals
   implicit none
   private
   public :: param_yaml_is_yaml, param_yaml_to_lines, PARAM_YAML_CORE_SECTIONS

   character(len=*), parameter :: PARAM_YAML_CORE_SECTIONS(*) = [character(len=24) :: &
      "time", "input", "output", "units", "checks", "collisions", "physics", "algorithms", "random", &
      "external_perturbers", "ringmoons", "swifter", "run_state", "retired"]
      !! The sections of the parameter schema; any other section is an extension's block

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


   subroutine param_yaml_to_lines(filename, lines, lcore, ierr, errmsg)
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
      ! Internals
      character(len=LINEMAX) :: buffer
      character(len=:), allocatable :: text, key, value, section, ext_name, prefix
      integer(I4B) :: unit, iostat, lineno, indent, child_indent, ext_indent
      logical :: lsection_core, lnested

      ierr = 0
      errmsg = ""
      allocate(lines(0), lcore(0))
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
            if (len(value) == 0) then ! A section, whose entries follow indented
               section = to_lower(key)
               lsection_core = any(PARAM_YAML_CORE_SECTIONS == section) .or. (section == "extensions")
               child_indent = -1
            else if (value(1:1) == "{") then ! A section as a flow mapping
               section = to_lower(key)
               lsection_core = any(PARAM_YAML_CORE_SECTIONS == section)
               call add_flow_mapping(value)
               section = ""
               lsection_core = .true.
               if (ierr /= 0) exit
            else ! A key outside any section
               section = ""
               lsection_core = .true.
               call add(key, value)
               if (ierr /= 0) exit
            end if
         else if (section == "extensions") then
            call add_extension_line()
            if (ierr /= 0) exit
         else
            if (len(section) == 0) then
               call fail("an indented key must belong to a section")
               exit
            end if
            if (child_indent < 0) child_indent = indent
            if (indent /= child_indent) then
               call fail("entries of a section must all have the same indentation, one level deep")
               exit
            end if
            ! Fortran may evaluate both operands of .or., so value(1:1) is read only when value has a character
            lnested = (len(value) == 0)
            if (.not. lnested) lnested = (value(1:1) == "{")
            if (lnested) then
               call fail("sections nest only one level deep")
               exit
            end if
            call add(key, value)
            if (ierr /= 0) exit
         end if
      end do
      close(unit)

      return

   contains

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
               call add(key, "true")
            else if (value(1:1) == "{") then
               call add(key, "true")
               prefix = to_upper(key) // "_"
               call add_flow_mapping(value)
               prefix = ""
            else
               lflag = any(to_lower(value) == [character(len=5) :: "true", "false", "yes", "no"])
               if (.not. lflag) then
                  call fail("an extension is given its settings indented under it, or as true or false")
                  return
               end if
               call add(key, value)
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
            call add(key, value)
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


      subroutine add(name, raw)
         !! Add one key and its value as a parameter line.
         implicit none
         character(len=*), intent(in) :: name !! The key
         character(len=*), intent(in) :: raw  !! Its value, as written
         character(len=:), allocatable :: converted, upper_name
         character(len=STRMAX) :: padded
         integer(I4B) :: nitems
         logical :: lskip

         upper_name = prefix // to_upper(name)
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
      end subroutine add


      subroutine add_flow_mapping(raw)
         !! Add the entries of a flow mapping, `{key: value, ...}`, on one line.
         implicit none
         character(len=*), intent(in) :: raw !! The mapping, with its braces
         character(len=:), allocatable :: inner, item, item_key, item_value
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
            if (item_value(1:1) == "{") then
               call fail("sections nest only one level deep, and the settings of an extension do not nest")
               return
            end if
            call add(item_key, item_value)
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
            if (verify(to_lower(pair_key), "abcdefghijklmnopqrstuvwxyz0123456789_") /= 0) then
               call fail("a key is a plain name of letters, digits and underscores: " // pair_key)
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

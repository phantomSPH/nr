!--------------------------------------------------------------------------!
! NR code — snapshots of an AMR hierarchy in the Phantom dump format
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module amr_dump
!
! Writes and reads a hierarchy of refined blocks (amr_hierarchy) in the
! Phantom native binary format (dump_utils), so that the snapshots can be
! visualised with splash or sarracen and an evolution restarted from them.
!
! Array block 1 has one "particle" per interior node of the root grid and
! of each refined block, in the order of the hierarchy (the root grid with
! i fastest, then nb^3 nodes per block):
!
!  - level (int*1), the refinement level of the node (0 on the root);
!  - apr_level (int*1) = 3 level + 1, with which splash, as for Phantom's
!    adaptive particle refinement, sets the mass of each node to
!    massoftype/2^(apr_level-1) = dx^3 (massoftype is the volume of a
!    root cell), so that every node has density m/h^3 = 1 and splash's
!    density-weighted projections do not favour the finer levels;
!  - x, y, z, its position;
!  - optionally, other fields at the nodes given by the caller (e.g.
!    curvature invariants for visualisation), ignored on restart; splash
!    takes the three arrays after z as the velocity (vx, vy, vz);
!  - the evolved variables, under the labels given by the caller;
!  - h = hfact dx (real*4, as in Phantom dumps), with dx the spacing of
!    the node's level and hfact = 1 as for splash's grid formats, so that
!    the weight m/(rho h^3) of every node is 1, as for the cells of the
!    grid formats splash reads (m = rho dx^3, h = dx); h is negative where a finer level covers the node, so that
!    splash (which skips h <= 0) shows every point once, at its finest
!    spacing.
!
! Array block 2 holds point masses (e.g. black-hole punctures) as sink
! particles (x, y, z, m, h), and array block 3 an array of reals for the
! caller (e.g. the running time integrals of its diagnostics).
!
! The header holds the root grid (nx, ny, nz, dx, dy, dz and the position
! of its first node xmin, ymin, zmin), the block size nb, the number of
! levels and blocks, the time, and the entries splash needs to treat the
! nodes as particles of one type (nparttot, ntypes, npartoftype, nptmass,
! massoftype, hfact, and the units udist, umass, utime, umagfd, all 1 in
! geometric units). The caller may add its own entries.
!
! :References: Price et al. (2018), PASA 35, e031 (the Phantom format)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, amr_hierarchy, dump_utils
!
 use kinds, only: dp
 use amr_hierarchy, only: amr_grid, amr_dx, amr_covered, amr_fill_all, amr_build_from_blocks, amr_find
 use dump_utils, only: dump_h, lenid, lentag, ndatatypes, i_int1, i_real, i_real4, i_real8, tag, int1, int2, int1o, &
      iversion, write_header, read_header, free_header, add_to_iheader, add_to_rheader, add_to_header, &
      extract, &
      write_block_header, read_block_header
 implicit none

 public :: amr_dump_write, amr_dump_open, amr_dump_grid, amr_dump_read

 !--fields at the interior nodes of a block, q(nx,ny,nz,nfield)
 type, public :: amr_fields
  real(dp), allocatable :: q(:,:,:,:)
 end type amr_fields

 private

 ! array blocks: nodes, point masses, the caller's reals
 integer, parameter :: nblockarr = 3
 ! positions, smoothing length and mass of a point mass
 integer, parameter :: nsinkprop = 5
 character(len=*), parameter :: sink_labels(nsinkprop) = ['x', 'y', 'z', 'm', 'h']
 character(len=*), parameter :: coord_labels(3) = ['x', 'y', 'z']

contains

!----------------------------------------------------------------
!+
!  Write the hierarchy g to a dump file with the file identifier fileid,
!  the labels of the evolved variables, the smoothing length factor hfact,
!  point masses xsink(5,nsink) (x, y, z, m, h) and the caller's reals aux.
!  hdr holds the caller's header entries (allocated by allocate_header)
!  and is released here. Optionally, further fields at the nodes of each
!  block, extra(0:nblk), with labels extra_labels
!+
!----------------------------------------------------------------
subroutine amr_dump_write(g, filename, fileid, labels, hfact, hdr, xsink, aux, ierr, extra, extra_labels)
 type(amr_grid), intent(in) :: g
 character(len=*), intent(in) :: filename, fileid, labels(:)
 real(dp), intent(in) :: hfact, xsink(:,:), aux(:)
 type(dump_h), intent(inout) :: hdr
 integer, intent(out) :: ierr
 type(amr_fields), intent(in), optional :: extra(0:)
 character(len=*), intent(in), optional :: extra_labels(:)
 integer(kind=8) :: ilen(nblockarr)
 integer :: nums(ndatatypes, nblockarr), iu, iv, d, nerr, nextra
 real(dp), allocatable :: buf(:)

 nextra = 0
 if (present(extra) .and. present(extra_labels)) nextra = size(extra_labels)
 ilen = [nnodes(g), int(size(xsink, 2), 8), int(size(aux), 8)]
 nums = 0
 nums(i_int1, 1) = 2
 nums(i_real, 1) = 3 + nextra + g%nvar
 nums(i_real4, 1) = 1
 if (ilen(2) > 0) nums(i_real, 2) = nsinkprop
 if (ilen(3) > 0) nums(i_real, 3) = 1

 nerr = 0
 call add_grid_header(g, ilen(1), size(xsink, 2), hfact, hdr, nerr)
 call open_dump_w(filename, fileid, iu, ierr)
 if (ierr /= 0) return
 call write_header(iu, hdr, ierr)
 call free_header(hdr, ierr)
 write(iu, iostat=ierr) nblockarr
 call write_block_header(nblockarr, ilen, nums, iu, ierr)

 ! nodes: level, position, smoothing length and the variables
 write(iu, iostat=ierr) tag('level')
 write(iu, iostat=ierr) node_levels(g)
 write(iu, iostat=ierr) tag('apr_level')
 write(iu, iostat=ierr) int(3*node_levels(g) + 1, 1)
 allocate(buf(ilen(1)))
 do d = 1, 3
    call gather_coord(g, d, buf)
    call write_real(iu, coord_labels(d), buf, nerr)
 enddo
 do iv = 1, nextra
    call gather_extra(g, extra, iv, buf)
    call write_real(iu, extra_labels(iv), buf, nerr)
 enddo
 do iv = 1, g%nvar
    call gather_var(g, iv, buf)
    call write_real(iu, labels(iv), buf, nerr)
 enddo
 ! h in single precision after the other reals, as Phantom writes it
 call gather_h(g, hfact, buf)
 write(iu, iostat=ierr) tag('h')
 write(iu, iostat=ierr) real(buf, 4)
 if (ierr /= 0) nerr = nerr + 1
 ! point masses and the caller's reals
 if (ilen(2) > 0) then
    do d = 1, nsinkprop
       call write_real(iu, sink_labels(d), xsink(d, :), nerr)
    enddo
 endif
 if (ilen(3) > 0) call write_real(iu, 'aux', aux, nerr)
 close(iu)
 if (nerr > 0) ierr = nerr

end subroutine amr_dump_write

!----------------------------------------------------------------
!+
!  Open a dump file and read its header, from which the caller sets up
!  the root grid (see amr_dump_grid) before calling amr_dump_read
!+
!----------------------------------------------------------------
subroutine amr_dump_open(filename, iu, hdr, ierr)
 character(len=*), intent(in) :: filename
 integer, intent(out) :: iu, ierr
 type(dump_h), intent(out) :: hdr
 character(len=lenid) :: fileid
 integer(kind=4) :: i1, i2, i3, iver
 real :: r1

 open(newunit=iu, file=filename, status='old', form='unformatted', iostat=ierr)
 if (ierr /= 0) return
 read(iu, iostat=ierr) i1, r1, i2, iver, i3
 if (ierr == 0) read(iu, iostat=ierr) fileid
 ! the magic numbers: same endianness and default real and integer sizes
 if (ierr == 0 .and. (i1 /= int1 .or. i2 /= int2 .or. i3 /= int1o)) ierr = 1
 if (ierr /= 0) then
    close(iu)
    return
 endif
 call read_header(iu, hdr, ierr)

end subroutine amr_dump_open

!----------------------------------------------------------------
!+
!  Root grid, block size and time from the header of a dump file
!+
!----------------------------------------------------------------
subroutine amr_dump_grid(hdr, n, dx, origin, nb, nvar, t, ierr)
 type(dump_h), intent(in) :: hdr
 integer, intent(out) :: n(3), nb, nvar, ierr
 real(dp), intent(out) :: dx(3), origin(3), t
 integer :: ierrs(14), d

 do d = 1, 3
    call extract('n'//coord_labels(d), n(d), hdr, ierrs(d))
    call extract('d'//coord_labels(d), dx(d), hdr, ierrs(3+d))
    call extract(coord_labels(d)//'min', origin(d), hdr, ierrs(6+d))
 enddo
 call extract('nb', nb, hdr, ierrs(10))
 call extract('nvar', nvar, hdr, ierrs(11))
 call extract('time', t, hdr, ierrs(12))
 ierr = count(ierrs(1:12) /= 0)

end subroutine amr_dump_grid

!----------------------------------------------------------------
!+
!  Read the arrays of an opened dump file (after its header) into the
!  hierarchy g, set up with the root grid of the dump and holding the
!  root only: the refined blocks are rebuilt from the levels and
!  positions of the nodes, then the variables of the given labels are
!  read and the ghost nodes filled. Returns the point masses
!  xsink(5,nsink) and the caller's reals aux, and closes the file
!+
!----------------------------------------------------------------
subroutine amr_dump_read(g, iu, labels, xsink, aux, ierr)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: iu
 character(len=*), intent(in) :: labels(:)
 real(dp), allocatable, intent(out) :: xsink(:,:), aux(:)
 integer, intent(out) :: ierr
 integer(kind=8) :: ilen(nblockarr)
 integer :: nums(ndatatypes, nblockarr), narr, iarr, k, i, iv
 integer(kind=1), allocatable :: lev(:)
 real(dp), allocatable :: buf(:), x(:,:)
 character(len=lentag) :: tg
 logical :: got(g%nvar)

 read(iu, iostat=ierr) narr
 if (ierr /= 0 .or. narr /= nblockarr) then
    ierr = 1
    close(iu)
    return
 endif
 call read_block_header(nblockarr, ilen, nums, iu, ierr)
 allocate(lev(ilen(1)), buf(ilen(1)), x(3, ilen(1)), xsink(nsinkprop, ilen(2)), aux(ilen(3)))
 got = .false.
 do iarr = 1, nblockarr
    do k = 1, ndatatypes
       do i = 1, nums(k, iarr)
          read(iu, iostat=ierr) tg
          if (ierr /= 0) exit
          if (iarr == 1 .and. k == i_int1 .and. tg == 'level') then
             read(iu, iostat=ierr) lev
          elseif (iarr == 1 .and. is_real8(k) .and. label_index(tg, coord_labels) > 0) then
             read(iu, iostat=ierr) x(label_index(tg, coord_labels), :)
          elseif (iarr == 1 .and. is_real8(k) .and. label_index(tg, labels) > 0) then
             ! the coordinates and levels come first: rebuild the blocks once
             if (.not. any(got)) call build_from_nodes(g, lev, x, ierr)
             if (ierr /= 0) exit
             iv = label_index(tg, labels)
             read(iu, iostat=ierr) buf
             call scatter_var(g, iv, buf)
             got(iv) = .true.
          elseif (iarr == 2 .and. is_real8(k) .and. label_index(tg, sink_labels) > 0) then
             read(iu, iostat=ierr) xsink(label_index(tg, sink_labels), :)
          elseif (iarr == 3 .and. is_real8(k) .and. tg == 'aux') then
             read(iu, iostat=ierr) aux
          else
             read(iu, iostat=ierr)
          endif
          if (ierr /= 0) exit
       enddo
    enddo
 enddo
 close(iu)
 if (ierr == 0 .and. .not. all(got)) ierr = 2
 if (ierr == 0) call amr_fill_all(g)

end subroutine amr_dump_read

!----------------------------------------------------------------
!+
!  Header entries of the grid and those splash needs
!+
!----------------------------------------------------------------
subroutine add_grid_header(g, nnode, nsink, hfact, hdr, nerr)
 type(amr_grid), intent(in) :: g
 integer(kind=8), intent(in) :: nnode
 integer, intent(in) :: nsink
 real(dp), intent(in) :: hfact
 type(dump_h), intent(inout) :: hdr
 integer, intent(inout) :: nerr
 integer :: ierr(25), d
 character(len=*), parameter :: units(4) = ['udist ', 'umass ', 'utime ', 'umagfd']

 ierr = 0
 call add_to_iheader(int(nnode), 'nparttot', hdr, ierr(1))
 call add_to_iheader(1, 'ntypes', hdr, ierr(2))
 call add_to_iheader(int(nnode), 'npartoftype', hdr, ierr(3))
 call add_to_iheader(1, 'nblocks', hdr, ierr(4))
 call add_to_iheader(nsink, 'nptmass', hdr, ierr(5))
 call add_to_iheader(g%nb, 'nb', hdr, ierr(6))
 call add_to_iheader(g%nlev, 'nlev', hdr, ierr(7))
 call add_to_iheader(g%nblk, 'nblk', hdr, ierr(8))
 call add_to_iheader(g%nvar, 'nvar', hdr, ierr(9))
 call add_to_rheader(g%t(0), 'time', hdr, ierr(10))
 call add_to_rheader(hfact, 'hfact', hdr, ierr(11))
 call add_to_rheader(product(g%dx0), 'massoftype', hdr, ierr(12))
 do d = 1, 3
    call add_to_iheader(g%n0(d), 'n'//coord_labels(d), hdr, ierr(12+d))
    call add_to_rheader(g%dx0(d), 'd'//coord_labels(d), hdr, ierr(15+d))
    call add_to_rheader(g%origin(d), coord_labels(d)//'min', hdr, ierr(18+d))
 enddo
 ! code units G = c = 1 and the unit of mass (Phantom's units, as real*8)
 do d = 1, 4
    call add_to_header(1._dp, trim(units(d)), hdr, ierr(21+d))
 enddo
 nerr = nerr + count(ierr /= 0)

end subroutine add_grid_header

!----------------------------------------------------------------
!+
!  Total number of interior nodes of the root grid and the blocks
!+
!----------------------------------------------------------------
integer(kind=8) function nnodes(g)
 type(amr_grid), intent(in) :: g

 nnodes = product(int(g%n0, 8)) + int(g%nblk, 8)*int(g%nb, 8)**3

end function nnodes

!----------------------------------------------------------------
!+
!  Index of the first node of block id (0 = the root grid) less one
!+
!----------------------------------------------------------------
integer(kind=8) function node_offset(g, id)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: id

 node_offset = 0_8
 if (id > 0) node_offset = product(int(g%n0, 8)) + int(id - 1, 8)*int(g%nb, 8)**3

end function node_offset

!----------------------------------------------------------------
!+
!  Refinement level of every node
!+
!----------------------------------------------------------------
function node_levels(g) result(lev)
 type(amr_grid), intent(in) :: g
 integer(kind=1), allocatable :: lev(:)
 integer :: id

 allocate(lev(nnodes(g)))
 do id = 0, g%nblk
    lev(node_offset(g, id)+1:node_offset(g, id)+nblock_nodes(g, id)) = int(g%blk(id)%level, 1)
 enddo

end function node_levels

!----------------------------------------------------------------
!+
!  Number of interior nodes of block id
!+
!----------------------------------------------------------------
integer(kind=8) function nblock_nodes(g, id)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: id

 associate(b => g%blk(id))
    nblock_nodes = int(b%nx, 8)*int(b%ny, 8)*int(b%nz, 8)
 end associate

end function nblock_nodes

!----------------------------------------------------------------
!+
!  Coordinate d of every node
!+
!----------------------------------------------------------------
subroutine gather_coord(g, d, buf)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: d
 real(dp), intent(out) :: buf(:)
 integer(kind=8) :: ip
 integer :: id, i, j, k
 real(dp) :: x(3)

 do id = 0, g%nblk
    associate(b => g%blk(id))
       ip = node_offset(g, id)
       do k = 1, b%nz
          do j = 1, b%ny
             do i = 1, b%nx
                ip = ip + 1
                call b%coord(i, j, k, x(1), x(2), x(3))
                buf(ip) = x(d)
             enddo
          enddo
       enddo
    end associate
 enddo

end subroutine gather_coord

!----------------------------------------------------------------
!+
!  Smoothing length of every node: hfact times the spacing of its
!  level, negative where a finer level covers the node
!+
!----------------------------------------------------------------
subroutine gather_h(g, hfact, buf)
 type(amr_grid), intent(in) :: g
 real(dp), intent(in) :: hfact
 real(dp), intent(out) :: buf(:)
 logical, allocatable :: mask(:,:,:)
 integer(kind=8) :: ip, n
 integer :: id
 real(dp) :: dxl(3)

 do id = 0, g%nblk
    associate(b => g%blk(id))
       allocate(mask(b%nx, b%ny, b%nz))
       call amr_covered(g, id, mask)
       ip = node_offset(g, id)
       n = nblock_nodes(g, id)
       dxl = amr_dx(g, b%level)
       buf(ip+1:ip+n) = merge(1._dp, -1._dp, reshape(mask, [n]))*hfact*dxl(1)
       deallocate(mask)
    end associate
 enddo

end subroutine gather_h

!----------------------------------------------------------------
!+
!  Variable iv at every node
!+
!----------------------------------------------------------------
subroutine gather_var(g, iv, buf)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: iv
 real(dp), intent(out) :: buf(:)
 integer(kind=8) :: ip, n
 integer :: id

 do id = 0, g%nblk
    associate(b => g%blk(id))
       ip = node_offset(g, id)
       n = nblock_nodes(g, id)
       buf(ip+1:ip+n) = reshape(b%u(1:b%nx, 1:b%ny, 1:b%nz, iv), [n])
    end associate
 enddo

end subroutine gather_var

!----------------------------------------------------------------
!+
!  Field iq of the caller's fields at every node
!+
!----------------------------------------------------------------
subroutine gather_extra(g, extra, iq, buf)
 type(amr_grid), intent(in) :: g
 type(amr_fields), intent(in) :: extra(0:)
 integer, intent(in) :: iq
 real(dp), intent(out) :: buf(:)
 integer(kind=8) :: ip, n
 integer :: id

 do id = 0, g%nblk
    ip = node_offset(g, id)
    n = nblock_nodes(g, id)
    buf(ip+1:ip+n) = reshape(extra(id)%q(:,:,:,iq), [n])
 enddo

end subroutine gather_extra

!----------------------------------------------------------------
!+
!  Set variable iv at the interior nodes of the root grid and of every
!  block from the values at the nodes in dump order
!+
!----------------------------------------------------------------
subroutine scatter_var(g, iv, buf)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: iv
 real(dp), intent(in) :: buf(:)
 integer(kind=8) :: ip
 integer :: id

 do id = 0, g%nblk
    associate(b => g%blk(id))
       ip = node_offset(g, id)
       b%u(1:b%nx, 1:b%ny, 1:b%nz, iv) = reshape(buf(ip+1:ip+nblock_nodes(g, id)), [b%nx, b%ny, b%nz])
    end associate
 enddo

end subroutine scatter_var

!----------------------------------------------------------------
!+
!  Rebuild the refined blocks from the levels and positions of the
!  nodes: block k starts at node n_root + (k-1) nb^3 + 1, whose position
!  gives its block coordinates on its level
!+
!----------------------------------------------------------------
subroutine build_from_nodes(g, lev, x, ierr)
 type(amr_grid), intent(inout) :: g
 integer(kind=1), intent(in) :: lev(:)
 real(dp), intent(in) :: x(:,:)
 integer, intent(out) :: ierr
 integer(kind=8) :: nroot, ip, nblk8
 integer, allocatable :: levb(:), c(:,:)
 integer :: k, nblk

 nroot = product(int(g%n0, 8))
 nblk8 = (size(lev, kind=8) - nroot)/int(g%nb, 8)**3
 nblk = int(nblk8)
 allocate(levb(nblk), c(3, nblk))
 do k = 1, nblk
    ip = nroot + int(k - 1, 8)*int(g%nb, 8)**3 + 1
    levb(k) = lev(ip)
    c(:, k) = nint((x(:, ip) - g%origin)/amr_dx(g, levb(k)))/g%nb
 enddo
 call amr_build_from_blocks(g, levb, c, ierr)
 ! the blocks must come back in the order of the dump
 if (ierr == 0) then
    do k = 1, nblk
       if (amr_find(g, levb(k), c(:, k)) /= k) ierr = 3
    enddo
 endif

end subroutine build_from_nodes

!----------------------------------------------------------------
!+
!  Write one real array with its tag
!+
!----------------------------------------------------------------
subroutine write_real(iu, label, arr, nerr)
 integer, intent(in) :: iu
 character(len=*), intent(in) :: label
 real(dp), intent(in) :: arr(:)
 integer, intent(inout) :: nerr
 integer :: ierr1, ierr2

 write(iu, iostat=ierr1) tag(label)
 write(iu, iostat=ierr2) arr
 if (ierr1 /= 0 .or. ierr2 /= 0) nerr = nerr + 1

end subroutine write_real

!----------------------------------------------------------------
!+
!  Arrays of data type k are 8-byte reals (the default real of the
!  build is 8 bytes)
!+
!----------------------------------------------------------------
logical function is_real8(k)
 integer, intent(in) :: k

 is_real8 = (k == i_real8 .or. (k == i_real .and. kind(0.) == 8))

end function is_real8

!----------------------------------------------------------------
!+
!  Position of a tag in a list of labels (0 if absent)
!+
!----------------------------------------------------------------
integer function label_index(tg, labels)
 character(len=*), intent(in) :: tg, labels(:)
 integer :: i

 label_index = 0
 do i = 1, size(labels)
    if (trim(adjustl(tg)) == trim(adjustl(labels(i)))) then
       label_index = i
       return
    endif
 enddo

end function label_index

!----------------------------------------------------------------
!+
!  Create a dump file and write the magic numbers (which tell the
!  reader the endianness and the default real and integer sizes) and
!  the file identifier
!+
!----------------------------------------------------------------
subroutine open_dump_w(filename, fileid, iu, ierr)
 character(len=*), intent(in) :: filename, fileid
 integer, intent(out) :: iu, ierr
 character(len=lenid) :: id

 open(newunit=iu, file=filename, status='replace', form='unformatted', iostat=ierr)
 if (ierr /= 0) return
 id = fileid
 write(iu, iostat=ierr) int1, real(int2), int2, iversion, int1o
 if (ierr == 0) write(iu, iostat=ierr) id

end subroutine open_dump_w

end module amr_dump

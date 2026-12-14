!--------------------------------------------------------------------------!
! NR code — slices of the 3+1 metric on nested boxes
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module slice_io
!
! Writes and reads the lapse, shift and spatial metric at one time on
! nbox nested cubic boxes about the origin, each of n^3 nodes including
! its faces, box k (1 = innermost) having half-width wmin 2^(k-1). A host
! code can interpolate the metric of a sequence of such slices in space
! and time instead of evolving it.
!
! File <prefix>_slice_NNNNN.dat (unformatted stream):
!   'NRSLICE1', t, npunc, xpunc(3,npunc), nbox, n, wmin,
!   then for each box, single precision on its n^3 nodes (x fastest),
!   alpha - 1, beta^i (3), gamma_ij - delta_ij (6: xx xy xz yy yz zz)
! The deviations from flat space keep single precision accurate where the
! metric is close to flat.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 integer, parameter, public :: slice_nfield = 10
 character(len=8), parameter :: magic = 'NRSLICE1'

 !--layout of the boxes of a slice
 type, public :: slice_spec
  integer :: n = 64, nbox = 4
  real(dp) :: wmin = 16._dp
 end type slice_spec

 !--a slice read from file: fields(slice_nfield, n, n, n, nbox)
 type, public :: slice_data
  type(slice_spec) :: spec
  real(dp) :: t = 0._dp
  integer :: npunc = 0
  real(dp), allocatable :: xpunc(:,:)
  real(4), allocatable :: f(:,:,:,:,:)
 end type slice_data

 abstract interface
  subroutine adm_point(x, alpha, beta, g3)
   import dp
   real(dp), intent(in) :: x(3)
   real(dp), intent(out) :: alpha, beta(3), g3(3, 3)
  end subroutine adm_point
 end interface

 public :: adm_point, slice_write, slice_read, slice_filename, slice_box_width, slice_node

 private

contains

!----------------------------------------------------------------
!+
!  File name of slice number i
!+
!----------------------------------------------------------------
function slice_filename(prefix, i) result(name)
 character(len=*), intent(in) :: prefix
 integer, intent(in) :: i
 character(len=len_trim(prefix) + 16) :: name

 write(name, '(a,a,i5.5,a)') trim(prefix), '_slice_', i, '.dat'

end function slice_filename

!----------------------------------------------------------------
!+
!  Half-width of box k and the position of node i (1..n) along one axis
!+
!----------------------------------------------------------------
pure real(dp) function slice_box_width(spec, k)
 type(slice_spec), intent(in) :: spec
 integer, intent(in) :: k

 slice_box_width = spec%wmin*2._dp**(k - 1)

end function slice_box_width

pure real(dp) function slice_node(spec, k, i)
 type(slice_spec), intent(in) :: spec
 integer, intent(in) :: k, i
 real(dp) :: w

 w = slice_box_width(spec, k)
 slice_node = -w + (i - 1)*2._dp*w/(spec%n - 1)

end function slice_node

!----------------------------------------------------------------
!+
!  Write slice number islice at time t, with the punctures at xpunc,
!  sampling the metric with adm_at
!+
!----------------------------------------------------------------
subroutine slice_write(spec, prefix, islice, t, xpunc, adm_at, ierr)
 type(slice_spec), intent(in) :: spec
 character(len=*), intent(in) :: prefix
 integer, intent(in) :: islice
 real(dp), intent(in) :: t, xpunc(:,:)
 procedure(adm_point) :: adm_at
 integer, intent(out) :: ierr
 real(4), allocatable :: f(:,:,:,:)
 real(dp) :: alpha, beta(3), g3(3, 3), x(3)
 integer :: iu, k, i, j, l, n

 n = spec%n
 allocate(f(slice_nfield, n, n, n))
 open(newunit=iu, file=slice_filename(prefix, islice), access='stream', form='unformatted', &
      status='replace', iostat=ierr)
 if (ierr /= 0) return
 write(iu) magic, t, size(xpunc, 2), xpunc, spec%nbox, n, spec%wmin
 do k = 1, spec%nbox
    !$omp parallel do default(shared) collapse(2) private(i, j, l, x, alpha, beta, g3)
    do l = 1, n
       do j = 1, n
          do i = 1, n
             x = [slice_node(spec, k, i), slice_node(spec, k, j), slice_node(spec, k, l)]
             call adm_at(x, alpha, beta, g3)
             f(:, i, j, l) = real([alpha - 1._dp, beta, g3(1, 1) - 1._dp, g3(1, 2), g3(1, 3), &
                                   g3(2, 2) - 1._dp, g3(2, 3), g3(3, 3) - 1._dp], kind=4)
          enddo
       enddo
    enddo
    !$omp end parallel do
    write(iu) f
 enddo
 close(iu)

end subroutine slice_write

!----------------------------------------------------------------
!+
!  Read a slice from file (ierr /= 0 if missing or not a slice)
!+
!----------------------------------------------------------------
subroutine slice_read(filename, s, ierr)
 character(len=*), intent(in) :: filename
 type(slice_data), intent(inout) :: s
 integer, intent(out) :: ierr
 character(len=8) :: tag
 integer :: iu, n, nb

 open(newunit=iu, file=filename, access='stream', form='unformatted', status='old', iostat=ierr)
 if (ierr /= 0) return
 read(iu, iostat=ierr) tag, s%t, s%npunc
 if (ierr /= 0 .or. tag /= magic) then
    ierr = 1
    close(iu)
    return
 endif
 if (allocated(s%xpunc)) deallocate(s%xpunc)
 allocate(s%xpunc(3, s%npunc))
 read(iu, iostat=ierr) s%xpunc, s%spec%nbox, s%spec%n, s%spec%wmin
 n = s%spec%n
 nb = s%spec%nbox
 if (allocated(s%f)) then
    if (any(shape(s%f) /= [slice_nfield, n, n, n, nb])) deallocate(s%f)
 endif
 if (.not. allocated(s%f)) allocate(s%f(slice_nfield, n, n, n, nb))
 if (ierr == 0) read(iu, iostat=ierr) s%f
 close(iu)

end subroutine slice_read

end module slice_io

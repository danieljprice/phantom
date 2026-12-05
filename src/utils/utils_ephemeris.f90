!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module ephemeris
!
! Download and read data files from the JPL horizons ephemeris service
!
! :References:
! https://ssd-api.jpl.nasa.gov/doc/horizons.html
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: datautils, fileutils
!
 implicit none
 integer, parameter :: ntag  = 13  ! quantities read as 'tag = value'
 integer, parameter :: nelem = 17
 integer, parameter :: nstate = 6
 ! optional quantities, given for some bodies only
 integer, parameter :: irotper  = 10  ! rotation period in hours (small bodies)
 integer, parameter :: iJ2el    = 11  ! J2 gravitational moment
 integer, parameter :: imoi     = 12  ! moment of inertia factor C/(MR^2)
 integer, parameter :: irotrate = 13  ! sidereal rotation rate in rad/s (planets)
 integer, parameter :: imasskg  = 14  ! mass in kg (satellites)
 integer, parameter :: iaxes    = 15  ! semi-axes a,b,c in km, elements 15-17 (satellites)

 public :: get_ephemeris,get_ephemeris_vectors,nelem,nstate,irotper,iJ2el,imoi,irotrate
 public :: imasskg,iaxes

 private

contains

!-----------------------------------------------------------------------
!+
!  read data files from the JPL Horizons ephemeris server
!+
!-----------------------------------------------------------------------
function get_ephemeris(object,got_elems,ierr,epoch) result(elems)
 use datautils, only:download_datafile
 character(len=*), intent(in)  :: object  ! name of the solar system object
 logical,          intent(out) :: got_elems(nelem)
 integer,          intent(out) :: ierr
 character(len=*), intent(in), optional :: epoch
 real :: elems(nelem)
 character(len=512) :: url
 character(len=60)  :: localfile
 character(len=:), allocatable :: filepath
 logical :: iexist
 integer :: ierr2

 ierr = 0
 localfile = trim(object)//trim(epoch_label(epoch))//'.txt'
 inquire(file=localfile,exist=iexist)
 if (.not.iexist) then
    if (present(epoch)) then
       call construct_horizons_api_url(trim(object),url,ierr,epoch=epoch)
    else
       call construct_horizons_api_url(trim(object),url,ierr)
    endif
    if (ierr /= 0) then
       print*,' ERROR: could not query horizons database for object='//trim(object)
       return
    endif
    call download_datafile(url=url,dir=localfile,filename='',filepath=filepath,ierr=ierr)
 else
    filepath = localfile
 endif

 call read_ephemeris_file(filepath,elems,got_elems,ierr2)
 if (ierr2 /= 0) ierr = ierr2

end function get_ephemeris

!-----------------------------------------------------------------------
!+
!  read cartesian state vectors from Horizons (center='10' = heliocentric)
!+
!-----------------------------------------------------------------------
function get_ephemeris_vectors(object,center,got_state,ierr,epoch) result(state)
 use datautils, only:download_datafile
 character(len=*), intent(in)  :: object
 character(len=*), intent(in)  :: center
 logical,          intent(out) :: got_state(nstate)
 integer,          intent(out) :: ierr
 character(len=*), intent(in), optional :: epoch
 real :: state(nstate)
 character(len=512) :: url
 character(len=70)  :: localfile
 character(len=:), allocatable :: filepath
 logical :: iexist
 integer :: ierr2

 ierr = 0
 localfile = trim(object)//'_c'//trim(center)//trim(epoch_label(epoch))//'.txt'
 inquire(file=localfile,exist=iexist)
 if (.not.iexist) then
    if (present(epoch)) then
       call construct_horizons_vectors_api_url(trim(object),trim(center),url,ierr,epoch=epoch)
    else
       call construct_horizons_vectors_api_url(trim(object),trim(center),url,ierr)
    endif
    if (ierr /= 0) then
       print*,' ERROR: could not query horizons database for object='//trim(object)
       return
    endif
    call download_datafile(url=url,dir=localfile,filename='',filepath=filepath,ierr=ierr)
 else
    filepath = localfile
 endif

 call read_ephemeris_vectors_file(filepath,state,got_state,ierr2)
 if (ierr2 /= 0) ierr = ierr2

end function get_ephemeris_vectors

!-----------------------------------------------------------------------
!+
!  Horizons COMMAND string for a named solar system object
!+
!-----------------------------------------------------------------------
subroutine horizons_command(object,cmd)
 character(len=*), intent(in)  :: object
 character(len=*), intent(out) :: cmd

 select case(trim(adjustl(object)))
 case('makemake')
    cmd='136472'   ! makemake barycentre
 case('ceres')
    cmd='A801 AA'  ! ceres barycentre
 case('eris')
    cmd= '20136199' ! eris barycentre
 case('haumea')
    cmd = '2016108' ! haumea barycentre
 case('pluto')
    cmd = '999' ! pluto body centre
 case('neptune')
    cmd = '899' ! neptune body centre
 case('uranus')
    cmd = '799' ! uranus body centre
 case('saturn')
    cmd = '699' ! saturn body centre
 case('jupiter')
    cmd = '599' ! jupiter body centre
 case('mars')
    cmd = '499' ! mars body centre
 case('phobos')
    cmd = '401' ! phobos M1
 case('deimos')
    cmd = '402' ! deimos M2
 case('earth')
    cmd = '399' ! earth
 case('venus')
    cmd = '299' ! venus barycentre
 case('mercury')
    cmd = '199' ! mercury barycentre
 case('sun')
    cmd = '10'  ! el sol
 case('moon')
    cmd = '301' ! luna
 case('apophis')
    cmd = '99942' ! 99942 Apophis
 case default
    cmd = trim(adjustl(object))
 end select

end subroutine horizons_command

!-----------------------------------------------------------------------
!+
!  start and end of a one day query: the epoch if given as
!  YYYY-MM-DD[ HH:MM...], otherwise today. The start is URL-escaped
!+
!-----------------------------------------------------------------------
subroutine get_epoch_range(start_epoch,end_epoch,epoch)
 character(len=*), intent(out) :: start_epoch,end_epoch
 character(len=*), intent(in), optional :: epoch
 integer :: values(8),year,month,day,ierr

 call date_and_time(values=values)
 year = values(1); month = values(2); day = values(3)
 write(start_epoch,"(i4.4,'-',i2.2,'-',i2.2)") year,month,day
 if (present(epoch)) then
    if (len_trim(epoch) > 0) then
       read(epoch(1:min(10,len(epoch))),"(i4.4,1x,i2.2,1x,i2.2)",iostat=ierr) year,month,day
       if (ierr == 0) then
          start_epoch = url_escape(trim(adjustl(epoch)))
       else
          call date_and_time(values=values)
          year = values(1); month = values(2); day = values(3)
          print "(a)",' ERROR parsing epoch '//trim(epoch)//' as YYYY-MM-DD, defaulting to '//trim(start_epoch)
       endif
    endif
 endif
 call next_day(year,month,day)
 write(end_epoch,"(i4.4,'-',i2.2,'-',i2.2)") year,month,day

end subroutine get_epoch_range

!-----------------------------------------------------------------------
!+
!  advance a calendar date by one day
!+
!-----------------------------------------------------------------------
subroutine next_day(year,month,day)
 integer, intent(inout) :: year,month,day
 integer, parameter :: ndays(12) = (/31,28,31,30,31,30,31,31,30,31,30,31/)
 integer :: nmonth
 logical :: leap

 leap = (mod(year,4)==0 .and. mod(year,100) /= 0) .or. mod(year,400)==0
 nmonth = ndays(month)
 if (month==2 .and. leap) nmonth = 29
 day = day + 1
 if (day > nmonth) then
    day = 1
    month = month + 1
    if (month > 12) then
       month = 1
       year = year + 1
    endif
 endif

end subroutine next_day

!-----------------------------------------------------------------------
!+
!  escape characters that are not allowed in a URL query (spaces)
!+
!-----------------------------------------------------------------------
function url_escape(string) result(escaped)
 character(len=*), intent(in) :: string
 character(len=3*len(string)) :: escaped
 integer :: i,j

 escaped = ''
 j = 0
 do i=1,len(string)
    if (string(i:i)==' ') then
       escaped(j+1:j+3) = '%20'
       j = j + 3
    else
       escaped(j+1:j+1) = string(i:i)
       j = j + 1
    endif
 enddo

end function url_escape

!-----------------------------------------------------------------------
!+
!  label for the cached file name: the epoch with spaces and colons
!  replaced, or blank if no epoch is given
!+
!-----------------------------------------------------------------------
function epoch_label(epoch) result(label)
 character(len=*), intent(in), optional :: epoch
 character(len=30) :: label
 integer :: i

 label = ''
 if (.not.present(epoch)) return
 if (len_trim(epoch)==0) return
 label = '_'//trim(adjustl(epoch))
 do i=1,len_trim(label)
    if (label(i:i)==' ' .or. label(i:i)==':') label(i:i) = '-'
 enddo

end function epoch_label

!-----------------------------------------------------------------------
!+
!  construct API call to the JPL Horizons ephemeris server
!+
!-----------------------------------------------------------------------
subroutine construct_horizons_api_url(object,url,ierr,epoch)
 character(len=*), intent(in)  :: object  ! name of the solar system object
 character(len=*), intent(out) :: url     ! url for query
 integer,          intent(out) :: ierr
 character(len=*), intent(in), optional :: epoch
 character(len=8)  :: cmd
 character(len=60) :: start_epoch,end_epoch

 ierr = 0
 call horizons_command(object,cmd)
 call get_epoch_range(start_epoch,end_epoch,epoch)
 url = "'https://ssd.jpl.nasa.gov/api/horizons.api?format=text&COMMAND='"//trim(cmd)// &
       "'&OBJ_DATA='YES'&MAKE_EPHEM='YES'&EPHEM_TYPE='ELEMENTS'&CENTER='500@10'&START_TIME='"&
        //trim(start_epoch)//"'&STOP_TIME='"//trim(end_epoch)// &
       "'&STEP_SIZE='1DAYS'&REF_SYSTEM='ICRF'&REF_PLANE='ECLIPTIC''"

end subroutine construct_horizons_api_url

!-----------------------------------------------------------------------
!+
!  construct API call for cartesian vectors w.r.t. a body
!+
!-----------------------------------------------------------------------
subroutine construct_horizons_vectors_api_url(object,center,url,ierr,epoch)
 character(len=*), intent(in)  :: object,center
 character(len=*), intent(out) :: url
 integer,          intent(out) :: ierr
 character(len=*), intent(in), optional :: epoch
 character(len=8)  :: cmd
 character(len=60) :: start_epoch,end_epoch

 ierr = 0
 call horizons_command(object,cmd)
 call get_epoch_range(start_epoch,end_epoch,epoch)
 url = "'https://ssd.jpl.nasa.gov/api/horizons.api?format=text&COMMAND='"//trim(cmd)// &
       "'&OBJ_DATA='NO'&MAKE_EPHEM='YES'&EPHEM_TYPE='VECTORS'&CENTER='500@"//trim(center)// &
       "'&START_TIME='"//trim(start_epoch)//"'&STOP_TIME='"//trim(end_epoch)// &
       "'&STEP_SIZE='1DAYS'&REF_SYSTEM='ICRF'&REF_PLANE='ECLIPTIC''"

end subroutine construct_horizons_vectors_api_url

!-----------------------------------------------------------------------
!+
!  read cartesian state vectors from a Horizons vector ephemeris file
!+
!-----------------------------------------------------------------------
subroutine read_ephemeris_vectors_file(file,state,got_state,ierr)
 character(len=*), intent(in)  :: file
 real,             intent(out) :: state(nstate)
 logical,          intent(out) :: got_state(nstate)
 integer,          intent(out) :: ierr
 integer :: iu
 character(len=80)  :: line
 character(len=*), parameter :: tag(nstate) = &
    (/'X ','Y ','Z ','VX','VY','VZ'/)
 logical :: start_vectors

 got_state(:) = .false.
 state(:) = 0.
 start_vectors = .false.

 open(newunit=iu,file=file,status='old',iostat=ierr)
 if (ierr /= 0) then
    print "(a)",' ERROR opening '//trim(file)
    return
 endif
 print "(/,a)",' > reading vector ephemeris from '//trim(file)
 do while (.not.all(got_state))
    read(iu,"(a)",iostat=ierr) line
    if (ierr /= 0) exit
    if (index(line,'$SOE') > 0) start_vectors = .true.
    if (start_vectors) then
       call read_vector_values(line,tag,state,got_state)
       if (all(got_state)) exit
    endif
 enddo
 close(iu)

 if (.not.all(got_state)) then
    print "(a)",' ERROR: could not read state vector from '//trim(file)
    ierr = 1
 else
    print "(a,6(1x,1pg12.4))",'   state (km, km/s) = ',state
    ierr = 0
 endif

end subroutine read_ephemeris_vectors_file

!-----------------------------------------------------------------------
!+
!  read X=, Y=, ... from a Horizons vector ephemeris line
!+
!-----------------------------------------------------------------------
subroutine read_vector_values(line,tag,state,got_state)
 character(len=*), intent(in)    :: line
 character(len=*), intent(in)    :: tag(:)
 real,             intent(inout) :: state(:)
 logical,          intent(inout) :: got_state(:)
 integer :: j

 do j=1,size(tag)
    if (.not.got_state(j)) call read_value(line,tag(j),state(j),got_state(j))
 enddo

end subroutine read_vector_values

!-----------------------------------------------------------------------
!+
!  read required information from the ephemeris data file
!+
!-----------------------------------------------------------------------
subroutine read_ephemeris_file(file,elems,got_elem,ierr)
 character(len=*), intent(in)  :: file
 real,             intent(out) :: elems(nelem)
 logical,          intent(out) :: got_elem(nelem)
 integer,          intent(out) :: ierr
 integer :: iu,j
 character(len=80)  :: line
 character(len=*), parameter :: tag(ntag) = &
    (/'A                    ',&
      'EC                   ',&
      'IN                   ',&
      'OM                   ',&
      'W                    ',&
      'TA                   ',&
      'GM km^3/s^2          ',&
      'Vol. Mean Radius km  ',&
      'Density g/cm^3       ',&
      'ROTPER               ',&
      'J2                   ',&
      'Moment of inertia    ',&
      'Rot. Rate rad/s      '/)
 character(len=len(tag)) :: alt_tag(2)
 logical :: start_elements

 ! give default parameters
 got_elem(:) = .false.
 elems(:) = 0.
 start_elements = .false.

 open(newunit=iu,file=file,status='old',iostat=ierr)
 if (ierr /= 0) then
    print "(a)",' ERROR opening '//trim(file)
    return
 endif
 print "(/,a)",' > reading ephemeris from '//trim(file)
 do while(ierr == 0)
    read(iu,"(a)",iostat=ierr) line

    ! do not start reading orbital elements until after the $SOE tag
    if (index(line,'$SOE') > 0) start_elements = .true.

    if (.not.start_elements) call read_satellite_properties(line,elems,got_elem)
    do j=1,ntag
       if (.not.got_elem(j)) then
          alt_tag(:) = tag(j)
          ! give alternatives as not all variables have consistent naming
          select case(j)
          case(9)
             alt_tag = ['Density g cm^-3  ','Density R=1195 km']
          case(8)
             alt_tag = ['RAD','   ']
          case(iJ2el)
             alt_tag = ['J2 IERS 2010     ','J2 IAU 2015      ']
          case(imoi)
             alt_tag = ['Mom. of Inertia  ','                 ']
          end select
          if (j > 6 .or. start_elements) call read_value(line,tag(j),elems(j),got_elem(j),alt_tag=alt_tag)
       endif
    enddo
 enddo
 print "(a,/)"
 ! satellites may give the mass and triaxial radii instead of GM and the mean radius
 do j=1,ntag
    if (j==7 .and. got_elem(imasskg)) cycle
    if (j==8 .and. got_elem(iaxes)) cycle
    if (.not.got_elem(j) .and. j < irotper) then
       print*,'WARNING: missing '//trim(tag(j))//' in '//trim(file)
    endif
 enddo
 close(iu)

end subroutine read_ephemeris_file

!-----------------------------------------------------------------------
!+
!  read the mass and the triaxial radii of natural satellites, given
!  in the Horizons header as e.g.
!    Radius (km)             = 13.1 x11.1 x9.3 Density (g cm^-3) = 1.90
!    Mass (10^20 kg )        =  1.08 (10^-4)   Geometric Albedo  = 0.06
!+
!-----------------------------------------------------------------------
subroutine read_satellite_properties(line,elems,got_elem)
 use fileutils, only:string_replace
 character(len=*), intent(in)    :: line
 real,             intent(inout) :: elems(nelem)
 logical,          intent(inout) :: got_elem(nelem)
 character(len=len(line)) :: string
 integer :: ieq,iend,ierr,n,m
 real    :: axes(3),val

 string = adjustl(line)
 ieq = index(string,'=')
 if (ieq <= 0) return
 if (index(string,'Radius (km)')==1 .and. .not.got_elem(iaxes)) then
    ! semi-axes a x b x c, or a single radius, up to the next quantity
    iend = index(string,'Density')-1
    if (iend <= ieq) iend = len_trim(string)
    string = string(ieq+1:iend)
    call string_replace(string,'x',' ')
    axes = 0.
    read(string,*,iostat=ierr) axes
    if (ierr /= 0) then
       read(string,*,iostat=ierr) axes(1)
       axes(2:3) = axes(1)
    endif
    if (ierr==0 .and. all(axes > 0.)) then
       elems(iaxes:iaxes+2) = axes
       got_elem(iaxes:iaxes+2) = .true.
    endif
 elseif (index(string,'Mass (10^')==1 .and. .not.got_elem(imasskg)) then
    ! mass = val x 10^n kg, with an optional factor (10^m) after the value
    read(string(10:),*,iostat=ierr) n
    if (ierr /= 0) return
    read(string(ieq+1:),*,iostat=ierr) val
    if (ierr /= 0) return
    m = 0
    iend = index(string(ieq+1:),'(10^')
    if (iend > 0) then
       string = string(ieq+iend+4:)
       iend = index(string,')')-1
       if (iend > 0) read(string(1:iend),*,iostat=ierr) m
       if (ierr /= 0) m = 0
    endif
    elems(imasskg) = val*10.**(n+m)
    got_elem(imasskg) = .true.
 endif

end subroutine read_satellite_properties

!-----------------------------------------------------------------------
!+
!  utility routine to read a var = blah string from the ephemeris file
!+
!-----------------------------------------------------------------------
subroutine read_value(line,tag,val,got_val,alt_tag)
 use fileutils, only:string_delete,string_replace,lcase
 character(len=*), intent(in)    :: line, tag
 real,             intent(out)   :: val
 logical,          intent(inout) :: got_val
 character(len=*), intent(in), optional :: alt_tag(:)
 character(len=len(line)) :: string
 integer :: j,k,ierr,iplus

 val = 0.
 if (.not.got_val) then
    ! make a copy of the line string
    string = ' '//lcase(line)

    call string_delete(string,'(planet)') ! pluto has GM(planet) km^3/s^2

    ! delete double spaces
    call string_replace(string,'  ',' ')
    call string_delete(string,'(')
    call string_delete(string,')')
    call string_delete(string,',')

    ! add space at start of string if necessary
    if (string(1:1) /= ' ') string = ' '//trim(string)

    ! search for ' TAG = value' in the line, including spaces
    ! to avoid confusion of A = val with TA= val
    j = index_to_end(string,' '//trim(lcase(tag))//' =')
    if (j <= 0) j = index_to_end(string,' '//trim(lcase(tag))//'=')

    ! try to match alternative tags if present
    if (j <= 0 .and. present(alt_tag)) then
       do k=1,size(alt_tag)
          if (len_trim(alt_tag(k)) > 0) then ! skip blank alt tags
             j = max(index_to_end(string,' '//trim(lcase(alt_tag(k)))//' ='),&
                     index_to_end(string,' '//trim(lcase(alt_tag(k)))//'='))
          endif
          if (j/=0) exit
       enddo
    endif

    ! if we get a match read the value from what is after the equals sign
    if (j > 0) then
       string = string(j:)  ! start

       ! strip error bars e.g. 3389.92+-0.04
       iplus = index(string,'+-')-2
       if (iplus<=0) iplus = len_trim(string)

       read(string(1:1+iplus),*,iostat=ierr) val
       if (ierr == 0) then
          !write(*,"(1x,a,g0)") trim(tag)//' = ',val
          ! mark this quantity as having already been read
          got_val = .true.
       else
          print*,' error reading '//trim(tag)//' from '//trim(string(1:1+iplus))
       endif
    endif
 endif

end subroutine read_value

!-----------------------------------------------------------------------
!+
!  helper function to search for substring in string and
!  return the position of the END of the substring
!+
!-----------------------------------------------------------------------
integer function index_to_end(string,substr) result(j)
 character(len=*), intent(in) :: string,substr

 j = index(string,trim(substr))
 if (j > 0) j = j + len_trim(substr)

end function index_to_end

end module ephemeris

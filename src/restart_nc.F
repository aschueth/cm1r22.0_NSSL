  MODULE restart_nc_module

  !-----------------------------------------------------------------------
  !  netCDF back end for CM1 restart files  (restart_format = 2)
  !
  !  restart_write and restart_read move three kinds of data:
  !    1) "header" items (scalars and small arrays), in a fixed order
  !    2) "info" integers that say which groups of fields are present
  !       (and the record counters at that point), in a fixed order
  !    3) 2D horizontal slices of fields, addressed by a stagger type
  !       (s,u,v,w) and a record number
  !
  !  For binary files these go to the rstfile, infofile, and s/u/v/w
  !  files.  For netCDF files, every header item and every field is a
  !  named netCDF variable, and small tables keep the original order:
  !    rst_hdr_names   : names of header items, in the order written
  !    rst_info        : the info integers, in the order written
  !    rst_rec_X_var   : variable name of each record of stagger X
  !    rst_rec_X_lev   : vertical level of each record of stagger X
  !  Because the order is preserved, the restart logic in restart_write
  !  and restart_read (including changing namelist settings, changing the
  !  number of processors, or interpolating to a new grid on restart) is
  !  exactly the same for both formats.
  !
  !  The tables are written when the file is closed.  Fields can be
  !  viewed or modified with standard netCDF tools, as long as variable
  !  names, dimensions, and the rst_* tables are left unchanged.
  !
  !  Only processor 0 reads/writes the netCDF file (restart_filetype=2).
  !-----------------------------------------------------------------------

#ifdef NETCDF
  use netcdf
#endif
  implicit none

  private
  public :: rnc_on, rnc_create, rnc_open, rnc_close,          &
            rnc_begin_field, rnc_put_slice, rnc_get_slice,    &
            rnc_put_info, rnc_get_info, rnc_more_info, hdr_put, hdr_get

  ! .true. while a netCDF restart file is open (processor 0 only):
  logical :: rnc_on = .false.

  integer, parameter :: nlen  = 32      ! max length of variable names
  integer, parameter :: nstag = 4       ! stagger types: s,u,v,w
  character(len=1), parameter, dimension(nstag) :: stagname = (/'s','u','v','w'/)
  integer, parameter :: rnc_version = 1 ! layout version of these files

  integer :: ncid = -1
  logical :: writing = .false.

  ! header sequence:
  integer :: nhdr = 0, ihdr = 0
  character(len=nlen), dimension(:), allocatable :: hdrname

  ! info sequence:
  integer :: ninfo = 0, iinfo = 0
  integer, dimension(:), allocatable :: infoval

  ! record tables (record number, stagger):
  integer, dimension(nstag) :: nrec = 0
  integer, dimension(:,:), allocatable :: recvarid,reclev

  ! field currently being written:
  integer :: cur_varid = -1
  integer :: cur_k1 = 1
  integer :: cur_nx = 0
  integer :: cur_ny = 0
  integer :: cur_stag = 0

  interface hdr_put
    module procedure hdr_put_i,hdr_put_r,hdr_put_d,hdr_put_l,        &
                     hdr_put_i1,hdr_put_r1,hdr_put_d1,hdr_put_r2
  end interface

  interface hdr_get
    module procedure hdr_get_i,hdr_get_r,hdr_get_d,hdr_get_l,        &
                     hdr_get_i1,hdr_get_r1,hdr_get_d1,hdr_get_r2
  end interface

  CONTAINS

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!  open / close
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

    subroutine rnc_create(fname)
    implicit none
    character(len=*), intent(in) :: fname
#ifdef NETCDF
    ! netCDF-4 (HDF5) format: allows defining variables at any time,
    ! and files larger than 4 GB.
    call chk( nf90_create(trim(fname),nf90_netcdf4,ncid) , 'create '//trim(fname) )
    call chk( nf90_put_att(ncid,nf90_global,'title','CM1 restart file') , 'att' )
    call chk( nf90_put_att(ncid,nf90_global,'cm1_restart_nc_version',rnc_version) , 'att' )
    call chk( nf90_put_att(ncid,nf90_global,'note',                                   &
              'Do not rename variables or change rst_* tables; see restart_nc.F') , 'att' )
    nhdr  = 0
    ninfo = 0
    nrec  = 0
    if( allocated(hdrname) ) deallocate( hdrname )
    if( allocated(infoval) ) deallocate( infoval )
    if( allocated(recvarid) ) deallocate( recvarid )
    if( allocated(reclev) ) deallocate( reclev )
    allocate( hdrname(256) )
    allocate( infoval(256) )
    allocate( recvarid(1024,nstag) )
    allocate( reclev(1024,nstag) )
    recvarid = 0
    reclev = 0
    cur_varid = -1
    writing = .true.
    rnc_on = .true.
#else
    call nonetcdf
#endif
    end subroutine rnc_create

!-----------------------------------------------------------------------

    logical function rnc_open(fname)
    ! Open an existing netCDF restart file and load its tables.
    ! Returns .false. if the file does not exist.
    implicit none
    character(len=*), intent(in) :: fname
#ifdef NETCDF
    integer :: status,varid,dimid,n,s,ver
    character(len=nlen) :: vname
    character(len=nlen), dimension(:), allocatable :: names

    rnc_open = .false.
    status = nf90_open(trim(fname),nf90_nowrite,ncid)
    if( status.ne.nf90_noerr ) return

    status = nf90_get_att(ncid,nf90_global,'cm1_restart_nc_version',ver)
    if( status.ne.nf90_noerr )then
      print *
      print *,'  ',trim(fname),' is not a cm1r22-style netcdf restart file '
      print *,'  (netcdf restart files from cm1r21 and earlier cannot be used) '
      print *
      call stopcm1
    endif

    ! header names:
    nhdr = getlen('rst_hdr_n')
    if( allocated(hdrname) ) deallocate( hdrname )
    allocate( hdrname(max(1,nhdr)) )
    if( nhdr.gt.0 )then
      call chk( nf90_inq_varid(ncid,'rst_hdr_names',varid) , 'rst_hdr_names' )
      call chk( nf90_get_var(ncid,varid,hdrname(1:nhdr)) , 'rst_hdr_names' )
    endif
    ihdr = 0

    ! info:
    ninfo = getlen('rst_info_n')
    if( allocated(infoval) ) deallocate( infoval )
    allocate( infoval(max(1,ninfo)) )
    if( ninfo.gt.0 )then
      call chk( nf90_inq_varid(ncid,'rst_info',varid) , 'rst_info' )
      call chk( nf90_get_var(ncid,varid,infoval(1:ninfo)) , 'rst_info' )
    endif
    iinfo = 0

    ! record tables:
    do s=1,nstag
      nrec(s) = getlen('rst_rec_'//stagname(s)//'_n')
    enddo
    if( allocated(recvarid) ) deallocate( recvarid )
    if( allocated(reclev) ) deallocate( reclev )
    allocate( recvarid(max(1,maxval(nrec)),nstag) )
    allocate( reclev(max(1,maxval(nrec)),nstag) )
    recvarid = 0
    reclev = 0
    do s=1,nstag
    if( nrec(s).gt.0 )then
      allocate( names(nrec(s)) )
      call chk( nf90_inq_varid(ncid,'rst_rec_'//stagname(s)//'_var',varid) , 'rec var' )
      call chk( nf90_get_var(ncid,varid,names) , 'rec var' )
      call chk( nf90_inq_varid(ncid,'rst_rec_'//stagname(s)//'_lev',varid) , 'rec lev' )
      call chk( nf90_get_var(ncid,varid,reclev(1:nrec(s),s)) , 'rec lev' )
      do n=1,nrec(s)
        if( n.eq.1 )then
          vname = ' '
        else
          vname = names(n-1)
        endif
        if( names(n).eq.vname )then
          recvarid(n,s) = recvarid(n-1,s)
        else
          call chk( nf90_inq_varid(ncid,trim(names(n)),recvarid(n,s)) , 'field '//trim(names(n)) )
        endif
      enddo
      deallocate( names )
    endif
    enddo

    print *
    print *,'  opened netcdf restart file ',trim(fname)
    print *,'    header items  = ',nhdr
    print *,'    info items    = ',ninfo
    print *,'    records s,u,v,w = ',nrec
    print *

    writing = .false.
    rnc_on = .true.
    rnc_open = .true.
#else
    rnc_open = .false.
#endif
    end function rnc_open

!-----------------------------------------------------------------------

    subroutine rnc_close()
    ! When writing: store the order tables, then close the file.
    implicit none
#ifdef NETCDF
    integer :: s,n,varid,dimn,dimc
    character(len=nlen), dimension(:), allocatable :: names

    if( .not. rnc_on ) return

    if( writing )then
      call chk( nf90_def_dim(ncid,'rst_name_len',nlen,dimc) , 'def_dim' )

      call chk( nf90_def_dim(ncid,'rst_hdr_n',max(1,nhdr),dimn) , 'def_dim' )
      call chk( nf90_def_var(ncid,'rst_hdr_names',nf90_char,(/dimc,dimn/),varid) , 'def_var' )
      if( nhdr.gt.0 ) call chk( nf90_put_var(ncid,varid,hdrname(1:nhdr)) , 'rst_hdr_names' )

      call chk( nf90_def_dim(ncid,'rst_info_n',max(1,ninfo),dimn) , 'def_dim' )
      call chk( nf90_def_var(ncid,'rst_info',nf90_int,(/dimn/),varid) , 'def_var' )
      if( ninfo.gt.0 ) call chk( nf90_put_var(ncid,varid,infoval(1:ninfo)) , 'rst_info' )

      do s=1,nstag
        call chk( nf90_def_dim(ncid,'rst_rec_'//stagname(s)//'_n',max(1,nrec(s)),dimn) , 'def_dim' )
        call chk( nf90_def_var(ncid,'rst_rec_'//stagname(s)//'_var',nf90_char,(/dimc,dimn/),varid) , 'def_var' )
        if( nrec(s).gt.0 )then
          allocate( names(nrec(s)) )
          do n=1,nrec(s)
            call chk( nf90_inquire_variable(ncid,recvarid(n,s),name=names(n)) , 'inquire' )
          enddo
          call chk( nf90_put_var(ncid,varid,names) , 'rec var' )
          deallocate( names )
        endif
        call chk( nf90_def_var(ncid,'rst_rec_'//stagname(s)//'_lev',nf90_int,(/dimn/),varid) , 'def_var' )
        if( nrec(s).gt.0 ) call chk( nf90_put_var(ncid,varid,reclev(1:nrec(s),s)) , 'rec lev' )
      enddo

      print *,'  netcdf restart: header items, info items, records s,u,v,w = ',nhdr,ninfo,nrec
    else
      ! reading: make sure everything in the file was used
      if( ihdr.ne.nhdr .or. iinfo.ne.ninfo )then
        print *
        print *,'  netcdf restart: warning: not all header/info items were read '
        print *,'    ihdr,nhdr   = ',ihdr,nhdr
        print *,'    iinfo,ninfo = ',iinfo,ninfo
        print *
      endif
    endif

    call chk( nf90_close(ncid) , 'close' )
    ncid = -1
    rnc_on = .false.
    writing = .false.
#endif
    end subroutine rnc_close

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!  fields
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

    subroutine rnc_begin_field(aname,stag,nxr,nyr,numk1,numk2,nx,ny,nz)
    ! Define a new field variable; the following slices go into it.
    ! If the name is already used, a suffix is added (eg, "tavg_2").
    implicit none
    character(len=*), intent(in) :: aname
    integer, intent(in) :: stag,nxr,nyr,numk1,numk2,nx,ny,nz
#ifdef NETCDF
    integer :: dimx,dimy,dimz,nk
    character(len=nlen) :: vname

    vname = uniquename(aname)

    dimx = getdim(xname(nxr,nx),nxr)
    dimy = getdim(yname(nyr,ny),nyr)
    nk = numk2-numk1+1
    if( nk.gt.1 )then
      dimz = getdim(zname(nk,nz),nk)
      call chk( nf90_def_var(ncid,trim(vname),nf90_float,(/dimx,dimy,dimz/),cur_varid) , 'def_var '//trim(vname) )
    else
      call chk( nf90_def_var(ncid,trim(vname),nf90_float,(/dimx,dimy/),cur_varid) , 'def_var '//trim(vname) )
    endif
    call chk( nf90_put_att(ncid,cur_varid,'stagger',stagname(stag)) , 'att' )
    if( numk1.ne.1 ) call chk( nf90_put_att(ncid,cur_varid,'first_level',numk1) , 'att' )
    cur_k1 = numk1
    cur_nx = nxr
    cur_ny = nyr
    cur_stag = stag
#endif
    end subroutine rnc_begin_field

!-----------------------------------------------------------------------

    subroutine rnc_put_slice(stag,orec,k,dat2)
    ! Write one horizontal slice (level k) of the current field, as
    ! record number orec of stagger type stag.
    implicit none
    integer, intent(in) :: stag,orec,k
    real, intent(in), dimension(:,:) :: dat2
#ifdef NETCDF
    integer :: lev,nd

    if( cur_varid.lt.0 .or. stag.ne.cur_stag )then
      print *,'  rnc_put_slice: no field defined for this stagger ',stag,cur_stag
      call stopcm1
    endif
    if( orec.ne.nrec(stag)+1 )then
      print *,'  rnc_put_slice: records out of order: ',stag,orec,nrec(stag)
      call stopcm1
    endif
    lev = k-cur_k1+1
    call chk( nf90_inquire_variable(ncid,cur_varid,ndims=nd) , 'inquire' )
    if( nd.eq.3 )then
      call chk( nf90_put_var(ncid,cur_varid,dat2(1:cur_nx,1:cur_ny),     &
                start=(/1,1,lev/),count=(/cur_nx,cur_ny,1/)) , 'put slice' )
    else
      call chk( nf90_put_var(ncid,cur_varid,dat2(1:cur_nx,1:cur_ny),     &
                start=(/1,1/),count=(/cur_nx,cur_ny/)) , 'put slice' )
    endif

    nrec(stag) = orec
    if( orec.gt.size(recvarid,1) ) call growrec()
    recvarid(orec,stag) = cur_varid
    reclev(orec,stag) = lev
#endif
    end subroutine rnc_put_slice

!-----------------------------------------------------------------------

    subroutine rnc_get_slice(stag,orec,nxr,nyr,dat2)
    ! Read record number orec of stagger type stag (an nxr x nyr slice).
    implicit none
    integer, intent(in) :: stag,orec,nxr,nyr
    real, intent(out), dimension(nxr,nyr) :: dat2
#ifdef NETCDF
    integer :: varid,nd,lev
    integer, dimension(3) :: dimids,lens
    character(len=nlen) :: vname

    if( orec.lt.1 .or. orec.gt.nrec(stag) )then
      print *,'  rnc_get_slice: record not in file: ',stagname(stag),orec,nrec(stag)
      call stopcm1
    endif
    varid = recvarid(orec,stag)
    lev = reclev(orec,stag)
    call chk( nf90_inquire_variable(ncid,varid,name=vname,ndims=nd,dimids=dimids) , 'inquire' )
    call chk( nf90_inquire_dimension(ncid,dimids(1),len=lens(1)) , 'inquire_dim' )
    call chk( nf90_inquire_dimension(ncid,dimids(2),len=lens(2)) , 'inquire_dim' )
    if( lens(1).ne.nxr .or. lens(2).ne.nyr )then
      print *,'  rnc_get_slice: size mismatch for ',trim(vname),': file=',lens(1:2),' expected=',nxr,nyr
      call stopcm1
    endif
    if( nd.eq.3 )then
      call chk( nf90_get_var(ncid,varid,dat2,start=(/1,1,lev/),count=(/nxr,nyr,1/)) , 'get '//trim(vname) )
    else
      call chk( nf90_get_var(ncid,varid,dat2,start=(/1,1/),count=(/nxr,nyr/)) , 'get '//trim(vname) )
    endif
#else
    dat2 = 0.0
#endif
    end subroutine rnc_get_slice

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!  info sequence
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

    subroutine rnc_put_info(ival)
    implicit none
    integer, intent(in) :: ival
    integer, dimension(:), allocatable :: tmp
    ninfo = ninfo+1
    if( ninfo.gt.size(infoval) )then
      allocate( tmp(2*size(infoval)) )
      tmp(1:size(infoval)) = infoval
      call move_alloc(tmp,infoval)
    endif
    infoval(ninfo) = ival
    end subroutine rnc_put_info

    logical function rnc_more_info()
    ! .true. if the file has info items that have not been read yet
    implicit none
    rnc_more_info = ( iinfo.lt.ninfo )
    end function rnc_more_info

    subroutine rnc_get_info(ival)
    implicit none
    integer, intent(out) :: ival
    iinfo = iinfo+1
    if( iinfo.gt.ninfo )then
      print *,'  rnc_get_info: no more info items in file ',ninfo
      call stopcm1
    endif
    ival = infoval(iinfo)
    end subroutine rnc_get_info

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!  header items:  binary (unit) if no netcdf file is open, else netcdf
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

    subroutine hdr_put_i(unit,name,x)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    integer, intent(in) :: x
    integer :: varid
    if( .not. rnc_on )then
      write(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_def(name,nf90_int,0,0,varid)
    call chk( nf90_put_var(ncid,varid,x) , 'put '//name )
#endif
    end subroutine hdr_put_i

    subroutine hdr_put_r(unit,name,x)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    real, intent(in) :: x
    integer :: varid
    if( .not. rnc_on )then
      write(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_def(name,nf90_float,0,0,varid)
    call chk( nf90_put_var(ncid,varid,x) , 'put '//name )
#endif
    end subroutine hdr_put_r

    subroutine hdr_put_d(unit,name,x)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    double precision, intent(in) :: x
    integer :: varid
    if( .not. rnc_on )then
      write(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_def(name,nf90_double,0,0,varid)
    call chk( nf90_put_var(ncid,varid,x) , 'put '//name )
#endif
    end subroutine hdr_put_d

    subroutine hdr_put_l(unit,name,x)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    logical, intent(in) :: x
    integer :: varid,ival
    if( .not. rnc_on )then
      write(unit) x
      return
    endif
#ifdef NETCDF
    ival = 0
    if( x ) ival = 1
    call hdr_def(name,nf90_int,0,0,varid)
    call chk( nf90_put_att(ncid,varid,'logical','1=true, 0=false') , 'att' )
    call chk( nf90_put_var(ncid,varid,ival) , 'put '//name )
#endif
    end subroutine hdr_put_l

    subroutine hdr_put_i1(unit,name,x)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    integer, intent(in), dimension(:) :: x
    integer :: varid
    if( .not. rnc_on )then
      write(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_def(name,nf90_int,size(x),0,varid)
    call chk( nf90_put_var(ncid,varid,x) , 'put '//name )
#endif
    end subroutine hdr_put_i1

    subroutine hdr_put_r1(unit,name,x)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    real, intent(in), dimension(:) :: x
    integer :: varid
    if( .not. rnc_on )then
      write(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_def(name,nf90_float,size(x),0,varid)
    call chk( nf90_put_var(ncid,varid,x) , 'put '//name )
#endif
    end subroutine hdr_put_r1

    subroutine hdr_put_d1(unit,name,x)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    double precision, intent(in), dimension(:) :: x
    integer :: varid
    if( .not. rnc_on )then
      write(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_def(name,nf90_double,size(x),0,varid)
    call chk( nf90_put_var(ncid,varid,x) , 'put '//name )
#endif
    end subroutine hdr_put_d1

    subroutine hdr_put_r2(unit,name,x)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    real, intent(in), dimension(:,:) :: x
    integer :: varid
    if( .not. rnc_on )then
      write(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_def(name,nf90_float,size(x,1),size(x,2),varid)
    call chk( nf90_put_var(ncid,varid,x) , 'put '//name )
#endif
    end subroutine hdr_put_r2

!-----------------------------------------------------------------------

    subroutine hdr_get_i(unit,x)
    integer, intent(in) :: unit
    integer, intent(out) :: x
    integer :: varid
    if( .not. rnc_on )then
      read(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_next(varid,1,0)
    call chk( nf90_get_var(ncid,varid,x) , 'get '//trim(hdrname(ihdr)) )
#endif
    end subroutine hdr_get_i

    subroutine hdr_get_r(unit,x)
    integer, intent(in) :: unit
    real, intent(out) :: x
    integer :: varid
    if( .not. rnc_on )then
      read(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_next(varid,1,0)
    call chk( nf90_get_var(ncid,varid,x) , 'get '//trim(hdrname(ihdr)) )
#endif
    end subroutine hdr_get_r

    subroutine hdr_get_d(unit,x)
    integer, intent(in) :: unit
    double precision, intent(out) :: x
    integer :: varid
    if( .not. rnc_on )then
      read(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_next(varid,1,0)
    call chk( nf90_get_var(ncid,varid,x) , 'get '//trim(hdrname(ihdr)) )
#endif
    end subroutine hdr_get_d

    subroutine hdr_get_l(unit,x)
    integer, intent(in) :: unit
    logical, intent(out) :: x
    integer :: varid,ival
    if( .not. rnc_on )then
      read(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_next(varid,1,0)
    call chk( nf90_get_var(ncid,varid,ival) , 'get '//trim(hdrname(ihdr)) )
    x = ( ival.ne.0 )
#endif
    end subroutine hdr_get_l

    subroutine hdr_get_i1(unit,x)
    integer, intent(in) :: unit
    integer, intent(inout), dimension(:) :: x
    integer :: varid,n
    if( .not. rnc_on )then
      read(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_next(varid,size(x),0,n)
    call chk( nf90_get_var(ncid,varid,x(1:n),start=(/1/),count=(/n/)) , 'get '//trim(hdrname(ihdr)) )
#endif
    end subroutine hdr_get_i1

    subroutine hdr_get_r1(unit,x)
    integer, intent(in) :: unit
    real, intent(inout), dimension(:) :: x
    integer :: varid,n
    if( .not. rnc_on )then
      read(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_next(varid,size(x),0,n)
    call chk( nf90_get_var(ncid,varid,x(1:n),start=(/1/),count=(/n/)) , 'get '//trim(hdrname(ihdr)) )
#endif
    end subroutine hdr_get_r1

    subroutine hdr_get_d1(unit,x)
    integer, intent(in) :: unit
    double precision, intent(inout), dimension(:) :: x
    integer :: varid,n
    if( .not. rnc_on )then
      read(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_next(varid,size(x),0,n)
    call chk( nf90_get_var(ncid,varid,x(1:n),start=(/1/),count=(/n/)) , 'get '//trim(hdrname(ihdr)) )
#endif
    end subroutine hdr_get_d1

    subroutine hdr_get_r2(unit,x)
    integer, intent(in) :: unit
    real, intent(inout), dimension(:,:) :: x
    integer :: varid,n
    if( .not. rnc_on )then
      read(unit) x
      return
    endif
#ifdef NETCDF
    call hdr_next(varid,size(x,1),size(x,2),n)
    call chk( nf90_get_var(ncid,varid,x) , 'get '//trim(hdrname(ihdr)) )
#endif
    end subroutine hdr_get_r2

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!  internal helpers
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

#ifdef NETCDF

    subroutine hdr_def(name,xtype,n1,n2,varid)
    ! Define a header variable (scalar if n1=0, 1D if n2=0, else 2D)
    ! and append it to the header sequence.
    implicit none
    character(len=*), intent(in) :: name
    integer, intent(in) :: xtype,n1,n2
    integer, intent(out) :: varid
    character(len=nlen) :: vname
    character(len=nlen), dimension(:), allocatable :: tmp
    integer :: d1,d2

    vname = uniquename(name)
    if( n1.eq.0 )then
      call chk( nf90_def_var(ncid,trim(vname),xtype,varid) , 'def_var '//trim(vname) )
    elseif( n2.eq.0 )then
      call chk( nf90_def_dim(ncid,trim(vname)//'_n',n1,d1) , 'def_dim '//trim(vname) )
      call chk( nf90_def_var(ncid,trim(vname),xtype,(/d1/),varid) , 'def_var '//trim(vname) )
    else
      call chk( nf90_def_dim(ncid,trim(vname)//'_n1',n1,d1) , 'def_dim '//trim(vname) )
      call chk( nf90_def_dim(ncid,trim(vname)//'_n2',n2,d2) , 'def_dim '//trim(vname) )
      call chk( nf90_def_var(ncid,trim(vname),xtype,(/d1,d2/),varid) , 'def_var '//trim(vname) )
    endif
    nhdr = nhdr+1
    if( nhdr.gt.size(hdrname) )then
      allocate( tmp(2*size(hdrname)) )
      tmp(1:size(hdrname)) = hdrname
      call move_alloc(tmp,hdrname)
    endif
    hdrname(nhdr) = vname
    end subroutine hdr_def

!-----------------------------------------------------------------------

    subroutine hdr_next(varid,n1,n2,ncount)
    ! Get the next header variable.  For 1D arrays, ncount returns the
    ! number of values to read (the smaller of file size and n1),
    ! matching binary reads that may read fewer values than written.
    implicit none
    integer, intent(out) :: varid
    integer, intent(in) :: n1,n2
    integer, intent(out), optional :: ncount
    integer :: nd,len1,len2
    integer, dimension(2) :: dimids

    ihdr = ihdr+1
    if( ihdr.gt.nhdr )then
      print *,'  netcdf restart: tried to read more header items than are in file ',nhdr
      call stopcm1
    endif
    call chk( nf90_inq_varid(ncid,trim(hdrname(ihdr)),varid) , 'header '//trim(hdrname(ihdr)) )
    call chk( nf90_inquire_variable(ncid,varid,ndims=nd,dimids=dimids) , 'inquire' )
    len1 = 1
    len2 = 1
    if( nd.ge.1 ) call chk( nf90_inquire_dimension(ncid,dimids(1),len=len1) , 'inquire_dim' )
    if( nd.ge.2 ) call chk( nf90_inquire_dimension(ncid,dimids(2),len=len2) , 'inquire_dim' )
    if( n2.gt.0 )then
      if( len1.ne.n1 .or. len2.ne.n2 )then
        print *,'  netcdf restart: size mismatch for ',trim(hdrname(ihdr)),len1,len2,n1,n2
        call stopcm1
      endif
    elseif( len1.lt.n1 )then
      print *,'  netcdf restart: ',trim(hdrname(ihdr)),' has ',len1,' values, need ',n1
      call stopcm1
    endif
    if( present(ncount) ) ncount = min(len1,n1)
    end subroutine hdr_next

!-----------------------------------------------------------------------

    character(len=nlen) function uniquename(name)
    ! Clean up a name and add a suffix (_2, _3, ...) if already used.
    implicit none
    character(len=*), intent(in) :: name
    character(len=nlen) :: base
    character(len=8) :: suf
    integer :: n,varid,i

    base = adjustl(name)
    do i=1,len_trim(base)
      if( base(i:i).eq.' ' ) base(i:i) = '_'
    enddo
    uniquename = base
    n = 1
    do while( nf90_inq_varid(ncid,trim(uniquename),varid).eq.nf90_noerr )
      n = n+1
      write(suf,'(i8)') n
      uniquename = trim(base)//'_'//trim(adjustl(suf))
    enddo
    end function uniquename

!-----------------------------------------------------------------------

    integer function getdim(name,n)
    ! Return id of dimension "name" with length n (define if needed).
    implicit none
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    integer :: len
    if( nf90_inq_dimid(ncid,trim(name),getdim).eq.nf90_noerr )then
      call chk( nf90_inquire_dimension(ncid,getdim,len=len) , 'inquire_dim' )
      if( len.ne.n )then
        print *,'  netcdf restart: dimension ',trim(name),' has length ',len,' not ',n
        call stopcm1
      endif
    else
      call chk( nf90_def_dim(ncid,trim(name),n,getdim) , 'def_dim '//trim(name) )
    endif
    end function getdim

    character(len=nlen) function xname(n,nx)
    integer, intent(in) :: n,nx
    if( n.eq.nx )then
      xname = 'xh'
    elseif( n.eq.nx+1 )then
      xname = 'xf'
    else
      write(xname,'(a,i0)') 'x',n
    endif
    end function xname

    character(len=nlen) function yname(n,ny)
    integer, intent(in) :: n,ny
    if( n.eq.ny )then
      yname = 'yh'
    elseif( n.eq.ny+1 )then
      yname = 'yf'
    else
      write(yname,'(a,i0)') 'y',n
    endif
    end function yname

    character(len=nlen) function zname(n,nz)
    integer, intent(in) :: n,nz
    if( n.eq.nz )then
      zname = 'zh'
    elseif( n.eq.nz+1 )then
      zname = 'zf'
    else
      write(zname,'(a,i0)') 'z',n
    endif
    end function zname

!-----------------------------------------------------------------------

    integer function getlen(dname)
    ! Length of a dimension (0 if it does not exist).
    implicit none
    character(len=*), intent(in) :: dname
    integer :: dimid
    getlen = 0
    if( nf90_inq_dimid(ncid,dname,dimid).eq.nf90_noerr )then
      call chk( nf90_inquire_dimension(ncid,dimid,len=getlen) , 'inquire_dim' )
    endif
    end function getlen

!-----------------------------------------------------------------------

    subroutine growrec()
    implicit none
    integer, dimension(:,:), allocatable :: tmp
    integer :: n
    n = size(recvarid,1)
    allocate( tmp(2*n,nstag) )
    tmp = 0
    tmp(1:n,:) = recvarid
    call move_alloc(tmp,recvarid)
    allocate( tmp(2*n,nstag) )
    tmp = 0
    tmp(1:n,:) = reclev
    call move_alloc(tmp,reclev)
    end subroutine growrec

!-----------------------------------------------------------------------

    subroutine chk(status,text)
    implicit none
    integer, intent(in) :: status
    character(len=*), intent(in) :: text
    if( status.ne.nf90_noerr )then
      print *
      print *,'  netcdf restart error: ',trim(text)
      print *,'  ',trim(nf90_strerror(status))
      print *
      call stopcm1
    endif
    end subroutine chk

#else

    subroutine nonetcdf()
    print *
    print *,'  restart_format = 2 requires compiling cm1 with netcdf '
    print *
    call stopcm1
    end subroutine nonetcdf

#endif

  END MODULE restart_nc_module

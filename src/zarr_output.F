  MODULE zarr_output

  !--------------------------------------------------------------------------
  !  Zarr (v2) output with ZFP compression for the 2d/3d model output
  !  (output_format = 3).  Output only; restart files are not affected.
  !
  !  LAST UPDATED:  2026-12-03
  !
  !  Layout:
  !    One directory store per run, cm1out.zarr (cm1out_i.zarr for
  !    output_interp = 1; cm1out.XX.zarr when nconfig > 1), with a time
  !    dimension.  Dimension names and coordinates follow CM1's netcdf output
  !    (xh,xf,yh,yf,zh,zf,time), so xarray.open_zarr gives the same dataset
  !    layout as xarray.open_dataset('cm1out.nc').
  !
  !    Every MPI rank compresses and writes its own subdomain as one chunk per
  !    variable per output time; nothing is gathered.  Chunks are therefore
  !    (1, levels, nj, ni), which requires an even decomposition
  !    (mod(nx,nodex) = mod(ny,nodey) = 0).  The last point of a staggered
  !    dimension (u at i = nx+1, etc.) goes in one extra edge chunk, written by
  !    the east/north-most ranks.  Rank 0 writes the JSON metadata (.zarray,
  !    .zattrs, consolidated .zmetadata) after all chunks for a time are done.
  !
  !    Chunks are ZFP streams with a full header, which the numcodecs "zfpy"
  !    codec decodes (python:  zarr, numcodecs, zfpy;  xarray.open_zarr).
  !    Each chunk is written to <name>.tmp and renamed into place.
  !
  !  Restarts:
  !    The time index is nwrite (saved in the restart file), so a restarted
  !    run adds its times to the existing store.  Restarting from an earlier
  !    restart file resets the time length to that point; later chunks are
  !    hidden and then overwritten.  A restart with a different nodex/nodey
  !    cannot append (the chunk shape differs) and stops with a message.
  !    Variables are listed in <store>/.cm1_vars, so every variable keeps the
  !    same time length even if the output list changes on restart (times at
  !    which a variable was not written read as NaN).
  !
  !  Compression (per variable; namelist group &zfp_accuracy, see
  !  README.namelist):
  !    'acc'      absolute error tolerance (ZFP fixed-accuracy mode)
  !    'prec'     number of uncompressed bit planes kept (fixed precision)
  !    'rate'     compressed bits per value (fixed rate)
  !    'lossless' ZFP reversible mode (exact)
  !    'none'     raw little-endian float32
  !  Defaults are in zfp_default below (by name, then by units); entries in
  !  &zfp_accuracy override them by name.  Defaults are modelled on LOFS
  !  (L. Orf, cm1r19.8-LOFS) with units converted (LOFS writes g/kg) and
  !  extended to every r22 output variable.
  !
  !  Needs -DZARR and -lzfp (zfp 1.x).  The zfp C library is called directly
  !  through bind(c); there is no C source.
  !--------------------------------------------------------------------------

  use iso_c_binding
  implicit none

  private
  public :: zarr_on, zfp_acc, maxzacc, zarr_read_nml, zarr_bcast_nml, zarr_setup_check, &
            zarr_prelim, zarr_put, zarr_finish

  logical :: zarr_on = .false.

  integer, parameter :: maxzacc = 1000
  type zfp_spec
    character(len=40) :: name  = ' '
    character(len=8)  :: mode  = ' '
    real              :: value = 0.0
  end type zfp_spec
  type(zfp_spec), dimension(maxzacc) :: zfp_acc
  namelist /zfp_accuracy/ zfp_acc

  ! compression modes:
  integer, parameter :: zm_none = 0, zm_acc = 1, zm_prec = 2, zm_rate = 3, zm_lossless = 4

  ! state for the current output time:
  character(len=256) :: store = ' '
  integer :: tindex = 0, nv = 0, kval = 0, kvalp1 = 0
  character(len=40), allocatable, dimension(:) :: vname,vunit
  character(len=60), allocatable, dimension(:) :: vdesc
  character(len=1),  allocatable, dimension(:) :: vgrid
  integer,           allocatable, dimension(:) :: vlevs,vmode
  double precision,  allocatable, dimension(:) :: vval,vbytes,vraw
  real :: rtime_now = 0.0
  logical :: printed51 = .false., printed71 = .false.

  ! coordinates (rank 0):
  real, allocatable, dimension(:) :: cxh,cxf,cyh,cyf,czh,czf

  ! work buffers:
  real(c_float),     allocatable, target, dimension(:) :: chunk
  integer(c_int8_t), allocatable, target, dimension(:) :: cbuf

#ifdef ZARR
  interface
    function zfp_field_2d(p,t,nx,ny) bind(c,name='zfp_field_2d') result(f)
      import :: c_ptr,c_int,c_size_t
      type(c_ptr), value :: p
      integer(c_int), value :: t
      integer(c_size_t), value :: nx,ny
      type(c_ptr) :: f
    end function
    function zfp_field_3d(p,t,nx,ny,nz) bind(c,name='zfp_field_3d') result(f)
      import :: c_ptr,c_int,c_size_t
      type(c_ptr), value :: p
      integer(c_int), value :: t
      integer(c_size_t), value :: nx,ny,nz
      type(c_ptr) :: f
    end function
    subroutine zfp_field_free(f) bind(c,name='zfp_field_free')
      import :: c_ptr
      type(c_ptr), value :: f
    end subroutine
    function zfp_stream_open(bs) bind(c,name='zfp_stream_open') result(zs)
      import :: c_ptr
      type(c_ptr), value :: bs
      type(c_ptr) :: zs
    end function
    subroutine zfp_stream_close(zs) bind(c,name='zfp_stream_close')
      import :: c_ptr
      type(c_ptr), value :: zs
    end subroutine
    function zfp_stream_set_accuracy(zs,tol) bind(c,name='zfp_stream_set_accuracy') result(r)
      import :: c_ptr,c_double
      type(c_ptr), value :: zs
      real(c_double), value :: tol
      real(c_double) :: r
    end function
    function zfp_stream_set_precision(zs,prec) bind(c,name='zfp_stream_set_precision') result(r)
      import :: c_ptr,c_int
      type(c_ptr), value :: zs
      integer(c_int), value :: prec
      integer(c_int) :: r
    end function
    function zfp_stream_set_rate(zs,rate,t,dims,align) bind(c,name='zfp_stream_set_rate') result(r)
      import :: c_ptr,c_double,c_int
      type(c_ptr), value :: zs
      real(c_double), value :: rate
      integer(c_int), value :: t,dims,align
      real(c_double) :: r
    end function
    subroutine zfp_stream_set_reversible(zs) bind(c,name='zfp_stream_set_reversible')
      import :: c_ptr
      type(c_ptr), value :: zs
    end subroutine
    function zfp_stream_maximum_size(zs,f) bind(c,name='zfp_stream_maximum_size') result(n)
      import :: c_ptr,c_size_t
      type(c_ptr), value :: zs,f
      integer(c_size_t) :: n
    end function
    function stream_open(buf,n) bind(c,name='stream_open') result(bs)
      import :: c_ptr,c_size_t
      type(c_ptr), value :: buf
      integer(c_size_t), value :: n
      type(c_ptr) :: bs
    end function
    subroutine stream_close(bs) bind(c,name='stream_close')
      import :: c_ptr
      type(c_ptr), value :: bs
    end subroutine
    subroutine zfp_stream_set_bit_stream(zs,bs) bind(c,name='zfp_stream_set_bit_stream')
      import :: c_ptr
      type(c_ptr), value :: zs,bs
    end subroutine
    subroutine zfp_stream_rewind(zs) bind(c,name='zfp_stream_rewind')
      import :: c_ptr
      type(c_ptr), value :: zs
    end subroutine
    function zfp_write_header(zs,f,mask) bind(c,name='zfp_write_header') result(n)
      import :: c_ptr,c_int,c_size_t
      type(c_ptr), value :: zs,f
      integer(c_int), value :: mask
      integer(c_size_t) :: n
    end function
    function zfp_compress(zs,f) bind(c,name='zfp_compress') result(n)
      import :: c_ptr,c_size_t
      type(c_ptr), value :: zs,f
      integer(c_size_t) :: n
    end function
  end interface
#endif

  ! from the C library (no C source needed):
  interface
    function c_mkdir(path,mode) bind(c,name='mkdir') result(r)
      import :: c_char,c_int
      character(kind=c_char), dimension(*) :: path
      integer(c_int), value :: mode
      integer(c_int) :: r
    end function
    function c_rename(old,new) bind(c,name='rename') result(r)
      import :: c_char,c_int
      character(kind=c_char), dimension(*) :: old,new
      integer(c_int) :: r
    end function
  end interface

  integer(c_int), parameter :: zfp_type_float = 3, zfp_header_full = 7

  CONTAINS

!-----------------------------------------------------------------------
!  namelist (rank 0 reads; called from param.F with unit 20 open)

    subroutine zarr_read_nml(iunit)
    implicit none
    integer, intent(in) :: iunit
    integer :: ios
    zfp_acc(:)%name  = ' '
    zfp_acc(:)%mode  = ' '
    zfp_acc(:)%value = 0.0
    rewind(iunit)
    read(iunit,nml=zfp_accuracy,iostat=ios)
    if( ios.gt.0 )then
      print *
      print *,'  error reading the zfp_accuracy section of namelist.input '
      print *,'  (each entry:  ''name'', ''mode'', value,   with mode = acc, prec, rate, lossless or none)'
      print *
      call stopcm1
    endif
    rewind(iunit)
    end subroutine zarr_read_nml

    subroutine zarr_bcast_nml()
#ifdef MPI
    use mpi
#endif
    implicit none
#ifdef MPI
    character(len=40), dimension(maxzacc) :: n40
    character(len=8),  dimension(maxzacc) :: m8
    real, dimension(maxzacc) :: vv
    integer :: ierr
    n40 = zfp_acc(:)%name
    m8  = zfp_acc(:)%mode
    vv  = zfp_acc(:)%value
    call MPI_BCAST(zarr_on,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(n40,40*maxzacc,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(m8 , 8*maxzacc,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(vv ,   maxzacc,MPI_REAL     ,0,MPI_COMM_WORLD,ierr)
    zfp_acc(:)%name  = n40
    zfp_acc(:)%mode  = m8
    zfp_acc(:)%value = vv
#endif
    end subroutine zarr_bcast_nml

!-----------------------------------------------------------------------
!  checks done once the decomposition is known (param.F)

    subroutine zarr_setup_check()
    use input, only : myid,nx,ny,nodex,nodey,output_filetype
    implicit none
    integer :: n
    character(len=8) :: m
#ifndef ZARR
    if( myid.eq.0 )then
      print *
      print *,'  output_format = 3 (zarr) requires CM1 to be compiled with -DZARR'
      print *,'  and linked with the zfp library (-lzfp) '
      print *
    endif
    call stopcm1
#endif
    if( mod(nx,nodex).ne.0 .or. mod(ny,nodey).ne.0 )then
      if( myid.eq.0 )then
        print *
        print *,'  output_format = 3 (zarr) needs an even decomposition: '
        print *,'    nx = ',nx,'  nodex = ',nodex
        print *,'    ny = ',ny,'  nodey = ',nodey
        print *,'  Choose a number of MPI processes for which nx and ny divide exactly '
        print *
      endif
      call stopcm1
    endif
    do n=1,maxzacc
      if( len_trim(zfp_acc(n)%name).eq.0 ) cycle
      m = zfp_acc(n)%mode
      if( m.ne.'acc' .and. m.ne.'prec' .and. m.ne.'rate' .and. m.ne.'lossless' .and. m.ne.'none' )then
        if( myid.eq.0 ) print *,'  zfp_accuracy:  unknown mode for ',trim(zfp_acc(n)%name),': ',trim(m)
        call stopcm1
      endif
      if( ( m.eq.'acc' .or. m.eq.'prec' .or. m.eq.'rate' ) .and. zfp_acc(n)%value.le.0.0 )then
        if( myid.eq.0 ) print *,'  zfp_accuracy:  value must be > 0 for ',trim(zfp_acc(n)%name)
        call stopcm1
      endif
    enddo
    if( myid.eq.0 .and. output_filetype.ne.1 )then
      print *,'  note:  output_format = 3 always writes one store (cm1out.zarr); output_filetype is ignored '
    endif
    end subroutine zarr_setup_check

!-----------------------------------------------------------------------
!  compression settings for one variable

    subroutine zfp_lookup(aname,aunit,agrid,mode,val)
    implicit none
    character(len=*), intent(in) :: aname,aunit,agrid
    integer, intent(out) :: mode
    double precision, intent(out) :: val
    integer :: n
    character(len=8) :: m
    real :: v

    do n=1,maxzacc
      if( len_trim(zfp_acc(n)%name).gt.0 .and. trim(zfp_acc(n)%name).eq.trim(aname) )then
        call setmode(zfp_acc(n)%mode,zfp_acc(n)%value,mode,val)
        return
      endif
    enddo
    call zfp_default(aname,aunit,agrid,m,v)
    call setmode(m,v,mode,val)
    end subroutine zfp_lookup

    subroutine setmode(m,v,mode,val)
    implicit none
    character(len=*), intent(in) :: m
    real, intent(in) :: v
    integer, intent(out) :: mode
    double precision, intent(out) :: val
    val = dble(v)
    if( m.eq.'acc' )then
      mode = zm_acc
    elseif( m.eq.'prec' )then
      mode = zm_prec
    elseif( m.eq.'rate' )then
      mode = zm_rate
    elseif( m.eq.'none' )then
      mode = zm_none
      val = 0.0d0
    else
      mode = zm_lossless
      val = 0.0d0
    endif
    end subroutine setmode

!-----------------------------------------------------------------------
!  Default compression for each output variable.
!  'acc' values are absolute error tolerances in the variable's units.
!  2d fields are small and default to lossless.

    subroutine zfp_default(aname,aunit,agrid,m,v)
    implicit none
    character(len=*), intent(in) :: aname,aunit,agrid
    character(len=8), intent(out) :: m
    real, intent(out) :: v
    character(len=40) :: u

    m = 'acc'
    v = 0.0
    u = adjustl(aunit)

    if( agrid.eq.'2' )then
      m = 'lossless'
      return
    endif

    select case( trim(aname) )
    ! winds (LOFS:  u,v,w 1e-3;  upert,vpert 1e-4)
    case('u','v','w','utavg','vtavg','wtavg','u0','v0','uinterp','vinterp','winterp')
      v = 1.0e-3
    case('upert','vpert')
      v = 1.0e-4
    ! thermodynamics (LOFS:  th 1e-2, thpert 5e-2;  tighter here)
    case('th','th0','thtavg','thpert','tmp')
      v = 1.0e-3
    case('prs','prs0','prspert')
      v = 1.0e-2
    case('pi','pi0')
      v = 1.0e-6
    case('pipert','pipb','pipdl','pipdn','pipc','pipturb')
      v = 1.0e-7
    case('rho','rhopert')
      v = 1.0e-5
    ! moisture (kg/kg;  LOFS:  qv 1e-3 g/kg = 1e-6 kg/kg)
    case('qv','qv0','qvtavg','qvpert')
      v = 1.0e-6
    case('rh','cldfra','cldfra_bl','edmf_a')
      v = 1.0e-4
    case('dbz')
      v = 0.1
    ! vorticity (LOFS 5e-4;  tighter here)
    case('xvort','yvort','zvort','xvorts','yvorts','zvorts')
      v = 1.0e-5
    case('pv')
      v = 1.0e-8
    case('p3_di','p3_di2','di3d_1','di3d_2','di3d_3')
      v = 1.0e-6
    case('phii3d_1','phii3d_2','phii3d_3')
      v = 1.0e-4
    case default
      ! by units:
      select case( trim(u) )
      case('m/s')
        v = 1.0e-3
      case('K')
        v = 1.0e-3
      case('Pa')
        v = 1.0e-2
      case('kg/kg')
        v = 1.0e-7
      case('kg/m^3')
        v = 1.0e-5
      case('kg/m3')
        v = 1.0e-2
      case('m/s/s','m/s^2')
        v = 1.0e-7
      case('K/s')
        v = 1.0e-7
      case('kg/kg/s','g/g/s')
        v = 1.0e-11
      case('1/s')
        v = 1.0e-5
      case('1/s^2')
        v = 1.0e-7
      case('m^2/s^2','m2/s2')
        v = 1.0e-4
      case('m^2/s^3')
        v = 1.0e-6
      case('m^2/s','m2/s')
        v = 1.0e-2
      case('m')
        v = 1.0e-2
      case('micron')
        v = 1.0e-2
      case('W/m^2')
        v = 1.0e-2
      case('dBZ')
        v = 0.1
      case default
        if( index(u,'#').gt.0 )then
          ! number concentrations:  wide dynamic range, keep relative precision
          m = 'prec'
          v = 20.0
        else
          ! unknown/nondimensional:  exact
          m = 'lossless'
        endif
      end select
    end select
    end subroutine zfp_default

!-----------------------------------------------------------------------
!  Called at the start of the writing pass (after the variable list is known).

    subroutine zarr_prelim(fnum,nwrite,rtime,n_out,name_output,desc_output,unit_output,  &
                           grid_output,levs_output,xfref,yfref,sigma,sigmaf,zh,zf)
    use input, only : myid,nx,ny,nk,maxk,ni,nj,nodex,nodey,ngxy,nconfig,outunitconv,   &
                      terrain_flag,ib,ie,jb,je,kb,ke,dowr,outfile
#ifdef MPI
    use mpi
#endif
    implicit none
    integer, intent(in) :: fnum,nwrite,n_out
    real, intent(in) :: rtime
    character(len=40), intent(in), dimension(:) :: name_output,unit_output
    character(len=60), intent(in), dimension(:) :: desc_output
    character(len=1),  intent(in), dimension(:) :: grid_output
    integer, intent(in), dimension(:) :: levs_output
    real, intent(in), dimension(1-ngxy:nx+ngxy+1) :: xfref
    real, intent(in), dimension(1-ngxy:ny+ngxy+1) :: yfref
    real, intent(in), dimension(kb:ke) :: sigma
    real, intent(in), dimension(kb:ke+1) :: sigmaf
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
    real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf

    integer :: n,i,j,k,ierr,ios,u,ival
    character(len=512) :: line
    logical :: ex,bad,doprint

    if( fnum.eq.51 )then
      if( nconfig.eq.1 )then
        store = 'cm1out.zarr'
      else
        write(store,'(a,i2.2,a)') 'cm1out.',nconfig,'.zarr'
      endif
    else
      store = 'cm1out_i.zarr'
    endif

    tindex = nwrite
    rtime_now = rtime
    kval = min(maxk,nk)
    kvalp1 = min(maxk+1,nk+1)

    if( allocated(vname) ) deallocate(vname,vunit,vdesc,vgrid,vlevs,vmode,vval,vbytes,vraw)
    allocate( vname(n_out),vunit(n_out),vdesc(n_out),vgrid(n_out),vlevs(n_out),vmode(n_out),  &
              vval(n_out),vbytes(n_out),vraw(n_out) )
    nv = 0
    do n=1,n_out
      ! interpolated output (fnum=71) has scalar-grid and 2d fields only (as in writeout_nc.F)
      if( fnum.ne.51 .and. grid_output(n).ne.'s' .and. grid_output(n).ne.'2' ) cycle
      nv = nv+1
      vname(nv) = name_output(n)
      vunit(nv) = unit_output(n)
      vdesc(nv) = desc_output(n)
      vgrid(nv) = grid_output(n)
      vlevs(nv) = levs_output(n)
      if( vgrid(nv).eq.'2' ) vlevs(nv) = 1
      call zfp_lookup(vname(nv),vunit(nv),vgrid(nv),vmode(nv),vval(nv))
    enddo
    vbytes = 0.0d0
    vraw = 0.0d0

    bad = .false.
    IF( myid.eq.0 )THEN
      ex = .false.
      ! restart check:  existing store must have the same chunk layout
      inquire(file=trim(store)//'/.zattrs',exist=ex)
      if( ex .and. tindex.gt.1 )then
        open(newunit=u,file=trim(store)//'/.zattrs',status='old',action='read')
        do
          read(u,'(a)',iostat=ios) line
          if( ios.ne.0 ) exit
          if( getint(line,'"cm1_chunk_x"',ival) )then
            if( ival.ne.ni ) bad = .true.
          endif
          if( getint(line,'"cm1_chunk_y"',ival) )then
            if( ival.ne.nj ) bad = .true.
          endif
          if( getint(line,'"nx"',ival) )then
            if( ival.ne.nx ) bad = .true.
          endif
          if( getint(line,'"ny"',ival) )then
            if( ival.ne.ny ) bad = .true.
          endif
        enddo
        close(u)
        if( bad )then
          print *
          print *,'  ',trim(store),' was written with a different grid or decomposition '
          print *,'  (chunk size must stay ni x nj = ',ni,' x ',nj,' to append). '
          print *,'  Rename/move the existing store, or use the same number of MPI processes. '
          print *
        endif
      endif
      if( .not. bad )then
        ierr = c_mkdir(trim(store)//c_null_char,int(o'755',c_int))
        do n=1,nv
          ierr = c_mkdir(trim(store)//'/'//trim(vname(n))//c_null_char,int(o'755',c_int))
        enddo
        do n=1,6
          ierr = c_mkdir(trim(store)//'/'//trim(coordname(n))//c_null_char,int(o'755',c_int))
        enddo
        ierr = c_mkdir(trim(store)//'/time'//c_null_char,int(o'755',c_int))
        ierr = c_mkdir(trim(store)//'/umove'//c_null_char,int(o'755',c_int))
        ierr = c_mkdir(trim(store)//'/vmove'//c_null_char,int(o'755',c_int))
      endif

      ! coordinates:
      if( allocated(cxh) ) deallocate(cxh,cxf,cyh,cyf,czh,czf)
      allocate( cxh(nx),cxf(nx+1),cyh(ny),cyf(ny+1),czh(kval),czf(kvalp1) )
      do i=1,nx
        cxh(i) = outunitconv*0.5*(xfref(i)+xfref(i+1))
      enddo
      do i=1,nx+1
        cxf(i) = outunitconv*xfref(i)
      enddo
      do j=1,ny
        cyh(j) = outunitconv*0.5*(yfref(j)+yfref(j+1))
      enddo
      do j=1,ny+1
        cyf(j) = outunitconv*yfref(j)
      enddo
      if( terrain_flag )then
        do k=1,kval
          czh(k) = outunitconv*sigma(k)
        enddo
        do k=1,kvalp1
          czf(k) = outunitconv*sigmaf(k)
        enddo
      else
        do k=1,kval
          czh(k) = outunitconv*zh(1,1,k)
        enddo
        do k=1,kvalp1
          czf(k) = outunitconv*zf(1,1,k)
        enddo
      endif

      doprint = ( fnum.eq.51 .and. .not. printed51 ) .or. ( fnum.ne.51 .and. .not. printed71 )
      if( doprint )then
        if( fnum.eq.51 ) printed51 = .true.
        if( fnum.ne.51 ) printed71 = .true.
        if( dowr ) write(outfile,*)
        if( dowr ) write(outfile,*) '  zarr output:  ',trim(store),'   (variable, zfp mode, value)'
        do n=1,nv
          if( dowr ) write(outfile,'(4x,a20,2x,a8,2x,es11.3)') vname(n),modename(vmode(n)),vval(n)
        enddo
        if( dowr ) write(outfile,*)
      endif
    ENDIF

#ifdef MPI
    call MPI_BCAST(bad,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
    ! directories must exist before any rank writes chunks:
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
#endif
    if( bad ) call stopcm1

    end subroutine zarr_prelim

!-----------------------------------------------------------------------
!  Write this rank's chunk(s) of one variable (called from writeo).

    subroutine zarr_put(aname,var,numi,numj,numk1,numk2)
    use input, only : ni,nj,ngxy,nodex,nodey,myi,myj
    implicit none
    character(len=*), intent(in) :: aname
    integer, intent(in) :: numi,numj,numk1,numk2
    real, intent(in), dimension(1-ngxy:numi+ngxy,1-ngxy:numj+ngxy,numk1:numk2) :: var

    integer :: iv,n,i,j,k,nz
    logical :: is2d,xst,yst

    iv = 0
    do n=1,nv
      if( trim(vname(n)).eq.trim(aname) )then
        iv = n
        exit
      endif
    enddo
    if( iv.eq.0 )then
      print *,'  zarr_put:  variable not in output list, skipped: ',trim(aname)
      return
    endif

    is2d = ( vgrid(iv).eq.'2' )
    nz = numk2-numk1+1
    xst = ( numi.eq.ni+1 )
    yst = ( numj.eq.nj+1 )

    if( allocated(chunk) )then
      if( size(chunk).lt.ni*nj*nz ) deallocate(chunk)
    endif
    if( .not. allocated(chunk) ) allocate( chunk(ni*nj*nz) )

    ! interior chunk (every rank):
    do k=1,nz
    do j=1,nj
    do i=1,ni
      chunk(i+(j-1)*ni+(k-1)*ni*nj) = var(i,j,numk1-1+k)
    enddo
    enddo
    enddo
    call put_chunk(iv,is2d,nz,myi-1,myj-1)

    ! edge chunks for the last point of a staggered dimension (padded by
    ! repeating the edge values, which ZFP compresses to almost nothing):
    if( xst .and. myi.eq.nodex )then
      do k=1,nz
      do j=1,nj
      do i=1,ni
        chunk(i+(j-1)*ni+(k-1)*ni*nj) = var(ni+1,j,numk1-1+k)
      enddo
      enddo
      enddo
      call put_chunk(iv,is2d,nz,nodex,myj-1)
    endif
    if( yst .and. myj.eq.nodey )then
      do k=1,nz
      do j=1,nj
      do i=1,ni
        chunk(i+(j-1)*ni+(k-1)*ni*nj) = var(i,nj+1,numk1-1+k)
      enddo
      enddo
      enddo
      call put_chunk(iv,is2d,nz,myi-1,nodey)
    endif
    if( xst .and. yst .and. myi.eq.nodex .and. myj.eq.nodey )then
      do k=1,nz
      do j=1,nj
      do i=1,ni
        chunk(i+(j-1)*ni+(k-1)*ni*nj) = var(ni+1,nj+1,numk1-1+k)
      enddo
      enddo
      enddo
      call put_chunk(iv,is2d,nz,nodex,nodey)
    endif

    end subroutine zarr_put

    subroutine put_chunk(iv,is2d,nz,ci,cj)
    use input, only : ni,nj
    implicit none
    integer, intent(in) :: iv,nz,ci,cj
    logical, intent(in) :: is2d
    character(len=512) :: path
    integer(c_size_t) :: nb

    if( is2d )then
      write(path,'(a,"/",a,"/",i0,".",i0,".",i0)') trim(store),trim(vname(iv)),tindex-1,cj,ci
    else
      write(path,'(a,"/",a,"/",i0,".0.",i0,".",i0)') trim(store),trim(vname(iv)),tindex-1,cj,ci
    endif
    call write_chunk(path,ni,nj,nz,is2d,vmode(iv),vval(iv),nb)
    vbytes(iv) = vbytes(iv) + dble(nb)
    vraw(iv)   = vraw(iv)   + 4.0d0*dble(ni)*dble(nj)*dble(nz)
    end subroutine put_chunk

!-----------------------------------------------------------------------
!  Compress chunk(1:nx*ny*nz) and write it to path (via path.tmp).

    subroutine write_chunk(path,nx,ny,nz,is2d,mode,val,nb)
    implicit none
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx,ny,nz,mode
    logical, intent(in) :: is2d
    double precision, intent(in) :: val
    integer(c_size_t), intent(out) :: nb
    integer :: u,ios,n
#ifdef ZARR
    type(c_ptr) :: fld,zs,bs
    integer(c_size_t) :: cap,hb
    real(c_double) :: rd
    integer(c_int) :: ri
#endif

    n = nx*ny*nz
    open(newunit=u,file=trim(path)//'.tmp',access='stream',form='unformatted',   &
         status='replace',action='write',iostat=ios)
    if( ios.ne.0 )then
      print *,'  zarr:  cannot open ',trim(path)//'.tmp'
      call stopcm1
    endif

    IF( mode.eq.zm_none )THEN
      write(u) chunk(1:n)
      nb = 4*int(n,c_size_t)
#ifdef ZARR
    ELSE
      if( is2d )then
        fld = zfp_field_2d(c_loc(chunk),zfp_type_float,int(nx,c_size_t),int(ny,c_size_t))
      else
        fld = zfp_field_3d(c_loc(chunk),zfp_type_float,int(nx,c_size_t),int(ny,c_size_t),int(nz,c_size_t))
      endif
      zs = zfp_stream_open(c_null_ptr)
      if( mode.eq.zm_acc )then
        rd = zfp_stream_set_accuracy(zs,real(val,c_double))
      elseif( mode.eq.zm_prec )then
        ri = zfp_stream_set_precision(zs,int(nint(val),c_int))
      elseif( mode.eq.zm_rate )then
        rd = zfp_stream_set_rate(zs,real(val,c_double),zfp_type_float,int(merge(2,3,is2d),c_int),0_c_int)
      else
        call zfp_stream_set_reversible(zs)
      endif
      cap = zfp_stream_maximum_size(zs,fld)
      if( allocated(cbuf) )then
        if( size(cbuf,kind=c_size_t).lt.cap ) deallocate(cbuf)
      endif
      if( .not. allocated(cbuf) ) allocate( cbuf(cap) )
      bs = stream_open(c_loc(cbuf),cap)
      call zfp_stream_set_bit_stream(zs,bs)
      call zfp_stream_rewind(zs)
      hb = zfp_write_header(zs,fld,zfp_header_full)
      nb = zfp_compress(zs,fld)
      call zfp_field_free(fld)
      call zfp_stream_close(zs)
      call stream_close(bs)
      if( hb.eq.0 .or. nb.eq.0 )then
        print *,'  zarr:  zfp compression failed for ',trim(path)
        call stopcm1
      endif
      write(u) cbuf(1:nb)
#endif
    ENDIF
    close(u)
    if( c_rename(trim(path)//'.tmp'//c_null_char,trim(path)//c_null_char).ne.0 )then
      print *,'  zarr:  rename failed for ',trim(path)
      call stopcm1
    endif
    end subroutine write_chunk

!-----------------------------------------------------------------------
!  After all ranks have written their chunks:  rank 0 writes metadata.

    subroutine zarr_finish()
    use input, only : myid,nx,ny,nz,ni,nj,nodex,nodey,dx,dy,imove,umove,vmove,aunit,dowr,outfile
#ifdef MPI
    use mpi
#endif
    implicit none
    integer :: n,m,u,uz,ios,ierr,nall
    double precision :: tb,tr
    double precision, allocatable, dimension(:) :: sb,sr
    character(len=40), allocatable, dimension(:) :: aname,aunit_
    character(len=60), allocatable, dimension(:) :: adesc
    character(len=1),  allocatable, dimension(:) :: agrid
    integer,           allocatable, dimension(:) :: alevs,amode
    double precision,  allocatable, dimension(:) :: aval
    character(len=:), allocatable :: js
    logical :: ex,first,found
    character(len=40) :: tname,tunit
    character(len=60) :: tdesc
    character(len=1) :: tgrid
    integer :: tlevs,tmode
    double precision :: tval

    allocate( sb(nv), sr(nv) )
#ifdef MPI
    call MPI_REDUCE(vbytes,sb,nv,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
    call MPI_REDUCE(vraw  ,sr,nv,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
#else
    sb = vbytes
    sr = vraw
#endif

    IF( myid.eq.0 )THEN

      ! variable list:  previous (from .cm1_vars) + current
      allocate( aname(nv+maxzacc),aunit_(nv+maxzacc),adesc(nv+maxzacc),agrid(nv+maxzacc),  &
                alevs(nv+maxzacc),amode(nv+maxzacc),aval(nv+maxzacc) )
      nall = 0
      do n=1,nv
        nall = nall+1
        aname(nall) = vname(n)
        aunit_(nall) = vunit(n)
        adesc(nall) = vdesc(n)
        agrid(nall) = vgrid(n)
        alevs(nall) = vlevs(n)
        amode(nall) = vmode(n)
        aval(nall) = vval(n)
      enddo
      inquire(file=trim(store)//'/.cm1_vars',exist=ex)
      if( ex .and. tindex.gt.1 )then
        open(newunit=u,file=trim(store)//'/.cm1_vars',status='old',action='read')
        do
          read(u,'(a40,1x,a1,1x,i6,1x,i2,1x,es24.16e3,1x,a40,1x,a60)',iostat=ios) tname,tgrid,tlevs,tmode,tval,tunit,tdesc
          if( ios.ne.0 ) exit
          found = .false.
          do m=1,nall
            if( trim(aname(m)).eq.trim(tname) ) found = .true.
          enddo
          if( .not. found .and. nall.lt.size(aname) )then
            nall = nall+1
            aname(nall) = tname
            aunit_(nall) = tunit
            adesc(nall) = tdesc
            agrid(nall) = tgrid
            alevs(nall) = tlevs
            amode(nall) = tmode
            aval(nall) = tval
          endif
        enddo
        close(u)
      endif
      open(newunit=u,file=trim(store)//'/.cm1_vars.tmp',status='replace',action='write')
      do n=1,nall
        write(u,'(a40,1x,a1,1x,i6,1x,i2,1x,es24.16e3,1x,a40,1x,a60)') aname(n),agrid(n),alevs(n),amode(n),aval(n),aunit_(n),adesc(n)
      enddo
      close(u)
      call frename(trim(store)//'/.cm1_vars')

      ! consolidated metadata, written alongside the individual files:
      open(newunit=uz,file=trim(store)//'/.zmetadata.tmp',status='replace',action='write')
      write(uz,'(a)') '{'
      write(uz,'(a)') '  "metadata": {'
      first = .true.

      js = '{"zarr_format": 2}'
      call put_meta(uz,first,'.zgroup',js)

      js = '{' // &
           '"title": "CM1 output", ' // &
           '"source": "CM1 r22.0 (output_format = 3: zarr + zfp)", ' // &
           '"nx": '//itoa(nx)//', "ny": '//itoa(ny)//', "nz": '//itoa(nz)//', ' // &
           '"dx": '//rtoa(dble(dx))//', "dy": '//rtoa(dble(dy))//', ' // &
           '"nodex": '//itoa(nodex)//', "nodey": '//itoa(nodey)//', ' // &
           '"cm1_chunk_x": '//itoa(ni)//', "cm1_chunk_y": '//itoa(nj)//'}'
      ! (one attribute per line in the .zattrs file, for the restart check)
      call put_meta(uz,first,'.zattrs',js,split=.true.)

      ! coordinates (single uncompressed chunk each):
      call put_coord(uz,first,'xh',cxh,'west-east location of scalar grid points',aunit,'X')
      call put_coord(uz,first,'xf',cxf,'west-east location of staggered u grid points',aunit,'X')
      call put_coord(uz,first,'yh',cyh,'south-north location of scalar grid points',aunit,'Y')
      call put_coord(uz,first,'yf',cyf,'south-north location of staggered v grid points',aunit,'Y')
      call put_coord(uz,first,'zh',czh,'nominal height of scalar grid points',aunit,'Z')
      call put_coord(uz,first,'zf',czf,'nominal height of staggered w grid points',aunit,'Z')

      ! time-dependent scalars (one chunk per time):
      call put_tscalar(uz,first,'time',dble(rtime_now),'time since beginning of simulation','seconds')
      if( imove.ge.1 )then
        call put_tscalar(uz,first,'umove',dble(umove),'umove','m/s')
        call put_tscalar(uz,first,'vmove',dble(vmove),'vmove','m/s')
      endif

      ! output variables:
      do n=1,nall
        js = zarray_json(agrid(n),alevs(n),amode(n),aval(n))
        call put_meta(uz,first,trim(aname(n))//'/.zarray',js)
        js = '{"_ARRAY_DIMENSIONS": '//dims_json(agrid(n),alevs(n))//', ' // &
             '"long_name": "'//jesc(adesc(n))//'", "units": "'//jesc(aunit_(n))//'", ' // &
             '"zfp_mode": "'//trim(modename(amode(n)))//'", "zfp_value": '//rtoa(aval(n))//'}'
        call put_meta(uz,first,trim(aname(n))//'/.zattrs',js)
      enddo

      write(uz,'(a)') ''
      write(uz,'(a)') '  },'
      write(uz,'(a)') '  "zarr_consolidated_format": 1'
      write(uz,'(a)') '}'
      close(uz)
      call frename(trim(store)//'/.zmetadata')

      ! compression summary:
      tb = sum(sb)
      tr = sum(sr)
      if( dowr .and. tb.gt.0.0d0 )then
        write(outfile,'(a,a,a,i0,a,f10.2,a,f10.2,a,f7.2)') '  zarr: ',trim(store),' t=',tindex-1,   &
              '  raw MB:',tr/1.0d6,'  written MB:',tb/1.0d6,'  ratio:',tr/tb
      endif
      ! per-variable compression for this time (the review table):
      open(newunit=u,file=trim(store)//'/.cm1_ratios.tmp',status='replace',action='write')
      write(u,'(a)') '# name  zfp_mode  zfp_value  raw_bytes  written_bytes  ratio   (last output time)'
      do n=1,nv
        if( sb(n).gt.0.0d0 )then
          write(u,'(a20,1x,a8,1x,es11.3,2(1x,f16.0),1x,f9.2)') vname(n),modename(vmode(n)),vval(n),sr(n),sb(n),sr(n)/sb(n)
        endif
      enddo
      close(u)
      call frename(trim(store)//'/.cm1_ratios')

      deallocate( aname,aunit_,adesc,agrid,alevs,amode,aval )
    ENDIF

    deallocate( sb, sr )
#ifdef MPI
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
#endif
    end subroutine zarr_finish

!-----------------------------------------------------------------------
!  metadata helpers (rank 0)

    subroutine put_meta(uz,first,key,js,split)
    implicit none
    integer, intent(in) :: uz
    logical, intent(inout) :: first
    character(len=*), intent(in) :: key,js
    logical, intent(in), optional :: split
    integer :: u,i,depth
    logical :: sp,inq
    character(len=512) :: path
    sp = .false.
    if( present(split) ) sp = split
    path = trim(store)//'/'//trim(key)
    open(newunit=u,file=trim(path)//'.tmp',status='replace',action='write')
    if( sp )then
      ! one attribute per line (top-level commas only)
      depth = 0
      inq = .false.
      write(u,'(a)') '{'
      i = 2
      do while( i.le.len(js)-1 )
        if( js(i:i).eq.'"' ) inq = .not. inq
        if( .not. inq .and. js(i:i).eq.',' .and. depth.eq.0 )then
          write(u,'(a)',advance='yes') ','
          i = i+2
          cycle
        endif
        if( .not. inq .and. (js(i:i).eq.'[' .or. js(i:i).eq.'{') ) depth = depth+1
        if( .not. inq .and. (js(i:i).eq.']' .or. js(i:i).eq.'}') ) depth = depth-1
        write(u,'(a)',advance='no') js(i:i)
        i = i+1
      enddo
      write(u,'(a)') ''
      write(u,'(a)') '}'
    else
      write(u,'(a)') js
    endif
    close(u)
    call frename(trim(path))
    if( first )then
      first = .false.
    else
      write(uz,'(a)') ','
    endif
    write(uz,'(a)',advance='no') '    "'//trim(key)//'": '//js
    end subroutine put_meta

    subroutine put_coord(uz,first,cname,c,desc,units,axis)
    implicit none
    integer, intent(in) :: uz
    logical, intent(inout) :: first
    character(len=*), intent(in) :: cname,desc,units,axis
    real, intent(in), dimension(:) :: c
    character(len=:), allocatable :: js
    integer :: u
    character(len=512) :: path
    js = '{"zarr_format": 2, "shape": ['//itoa(size(c))//'], "chunks": ['//itoa(size(c))//'], ' // &
         '"dtype": "<f4", "compressor": null, "fill_value": "NaN", "order": "C", "filters": null, ' // &
         '"dimension_separator": "."}'
    call put_meta(uz,first,cname//'/.zarray',js)
    js = '{"_ARRAY_DIMENSIONS": ["'//cname//'"], "long_name": "'//desc//'", "units": "'//trim(units)//'", "axis": "'//axis//'"}'
    call put_meta(uz,first,cname//'/.zattrs',js)
    path = trim(store)//'/'//cname//'/0'
    open(newunit=u,file=trim(path)//'.tmp',access='stream',form='unformatted',status='replace',action='write')
    write(u) c
    close(u)
    call frename(trim(path))
    end subroutine put_coord

    subroutine put_tscalar(uz,first,cname,val,desc,units)
    implicit none
    integer, intent(in) :: uz
    logical, intent(inout) :: first
    character(len=*), intent(in) :: cname,desc,units
    double precision, intent(in) :: val
    character(len=:), allocatable :: js
    integer :: u
    character(len=512) :: path
    js = '{"zarr_format": 2, "shape": ['//itoa(tindex)//'], "chunks": [1], ' // &
         '"dtype": "<f8", "compressor": null, "fill_value": "NaN", "order": "C", "filters": null, ' // &
         '"dimension_separator": "."}'
    call put_meta(uz,first,cname//'/.zarray',js)
    if( cname.eq.'time' )then
      js = '{"_ARRAY_DIMENSIONS": ["time"], "long_name": "'//desc//'", "units": "'//units//'", "axis": "T"}'
    else
      js = '{"_ARRAY_DIMENSIONS": ["time"], "long_name": "'//desc//'", "units": "'//units//'"}'
    endif
    call put_meta(uz,first,cname//'/.zattrs',js)
    write(path,'(a,"/",a,"/",i0)') trim(store),cname,tindex-1
    open(newunit=u,file=trim(path)//'.tmp',access='stream',form='unformatted',status='replace',action='write')
    write(u) val
    close(u)
    call frename(trim(path))
    end subroutine put_tscalar

    function zarray_json(g,levs,mode,val) result(js)
    use input, only : nx,ny,ni,nj
    implicit none
    character(len=1), intent(in) :: g
    integer, intent(in) :: levs,mode
    double precision, intent(in) :: val
    character(len=:), allocatable :: js,shp,chk,cmp
    integer :: gx,gy
    gx = nx
    gy = ny
    if( g.eq.'u' .or. g.eq.'y' .or. g.eq.'z' ) gx = nx+1
    if( g.eq.'v' .or. g.eq.'x' .or. g.eq.'z' ) gy = ny+1
    if( g.eq.'2' )then
      shp = '['//itoa(tindex)//', '//itoa(gy)//', '//itoa(gx)//']'
      chk = '[1, '//itoa(nj)//', '//itoa(ni)//']'
    else
      shp = '['//itoa(tindex)//', '//itoa(levs)//', '//itoa(gy)//', '//itoa(gx)//']'
      chk = '[1, '//itoa(levs)//', '//itoa(nj)//', '//itoa(ni)//']'
    endif
    ! numcodecs ZFPY modes:  2 fixed rate, 3 fixed precision, 4 fixed accuracy, 5 reversible
    select case( mode )
    case( zm_none )
      cmp = 'null'
    case( zm_acc )
      cmp = '{"id": "zfpy", "mode": 4, "tolerance": '//rtoa(val)//', "rate": -1, "precision": -1}'
    case( zm_prec )
      cmp = '{"id": "zfpy", "mode": 3, "tolerance": -1, "rate": -1, "precision": '//itoa(nint(val))//'}'
    case( zm_rate )
      cmp = '{"id": "zfpy", "mode": 2, "tolerance": -1, "rate": '//rtoa(val)//', "precision": -1}'
    case default
      cmp = '{"id": "zfpy", "mode": 5, "tolerance": -1, "rate": -1, "precision": -1}'
    end select
    js = '{"zarr_format": 2, "shape": '//shp//', "chunks": '//chk//', "dtype": "<f4", ' // &
         '"compressor": '//cmp//', "fill_value": "NaN", "order": "C", "filters": null, ' // &
         '"dimension_separator": "."}'
    end function zarray_json

    function dims_json(g,levs) result(js)
    implicit none
    character(len=1), intent(in) :: g
    integer, intent(in) :: levs
    character(len=:), allocatable :: js,xd,yd,zd
    xd = 'xh'
    yd = 'yh'
    if( g.eq.'u' .or. g.eq.'y' .or. g.eq.'z' ) xd = 'xf'
    if( g.eq.'v' .or. g.eq.'x' .or. g.eq.'z' ) yd = 'yf'
    if( levs.eq.kval )then
      zd = 'zh'
    elseif( levs.eq.kvalp1 )then
      zd = 'zf'
    else
      zd = 'nz'//itoa(levs)
    endif
    if( g.eq.'2' )then
      js = '["time", "'//yd//'", "'//xd//'"]'
    else
      js = '["time", "'//zd//'", "'//yd//'", "'//xd//'"]'
    endif
    end function dims_json

    subroutine frename(path)
    implicit none
    character(len=*), intent(in) :: path
    if( c_rename(trim(path)//'.tmp'//c_null_char,trim(path)//c_null_char).ne.0 )then
      print *,'  zarr:  rename failed for ',trim(path)
      call stopcm1
    endif
    end subroutine frename

    logical function getint(line,key,ival)
    implicit none
    character(len=*), intent(in) :: line,key
    integer, intent(out) :: ival
    integer :: i,j,ios
    getint = .false.
    ival = 0
    i = index(line,key)
    if( i.eq.0 ) return
    j = i+len(key)
    i = index(line(j:),':')
    if( i.eq.0 ) return
    read(line(j+i:),*,iostat=ios) ival
    if( ios.ne.0 )then
      ! value followed by a comma
      j = j+i
      i = index(line(j:),',')
      if( i.gt.1 )then
        read(line(j:j+i-2),*,iostat=ios) ival
      endif
    endif
    getint = ( ios.eq.0 )
    end function getint

    function itoa(i) result(s)
    implicit none
    integer, intent(in) :: i
    character(len=:), allocatable :: s
    character(len=24) :: t
    write(t,'(i0)') i
    s = trim(t)
    end function itoa

    function rtoa(x) result(s)
    implicit none
    double precision, intent(in) :: x
    character(len=:), allocatable :: s
    character(len=32) :: t
    write(t,'(es24.16e3)') x
    s = trim(adjustl(t))
    end function rtoa

    function jesc(a) result(s)
    implicit none
    character(len=*), intent(in) :: a
    character(len=:), allocatable :: s
    integer :: i
    s = ''
    do i=1,len_trim(a)
      if( a(i:i).eq.'"' .or. a(i:i).eq.achar(92) )then
        s = s//achar(92)//a(i:i)
      elseif( iachar(a(i:i)).lt.32 )then
        s = s//' '
      else
        s = s//a(i:i)
      endif
    enddo
    end function jesc

    function modename(mode) result(s)
    implicit none
    integer, intent(in) :: mode
    character(len=8) :: s
    select case( mode )
    case( zm_none )
      s = 'none'
    case( zm_acc )
      s = 'acc'
    case( zm_prec )
      s = 'prec'
    case( zm_rate )
      s = 'rate'
    case default
      s = 'lossless'
    end select
    end function modename

    function coordname(n) result(s)
    implicit none
    integer, intent(in) :: n
    character(len=2) :: s
    character(len=2), dimension(6), parameter :: c = (/'xh','xf','yh','yf','zh','zf'/)
    s = c(n)
    end function coordname

  END MODULE zarr_output

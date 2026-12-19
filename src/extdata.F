  MODULE ext_module

  !-----------------------------------------------------------------------
  !  Initial and lateral boundary conditions from an external model:
  !  HRRR (GRIB2 native-level files, needs -DEXTGRIB and ecCodes) or WRF
  !  (wrfout netCDF files).  See README.extdata.
  !
  !  ext_read = 1:
  !    - the CM1 domain is centred at (ctrlat,ctrlon), with x and y along
  !      the external model's (Lambert conformal) grid, so its grid-relative
  !      winds are CM1's u and v;
  !    - each external time is processed onto CM1's levels on the external
  !      model's own horizontal grid (a region covering the CM1 domain),
  !      with the terrain flattened (below);
  !    - the base state is the domain mean of the first time (written to
  !      input_sounding_ext and read by base.F as with isnd = 7);
  !    - the result is written to cm1ext.nc in the format of cm1nest.nc,
  !      and the run is driven by it as a one-way nest (nest.F):  initial
  !      conditions, ghost points, boundary faces, and relaxation zone,
  !      linear in time between the external times;
  !    - the model date/time is set to the first external time, fcor (with
  !      icor = 1) from ctrlat, and (with a surface model) the surface and
  !      soil fields from the first external time.
  !
  !  Terrain (ext_terrain = 0, the default) is flattened as below.  With
  !  ext_terrain = 1 (terrain_flag = .true.), CM1's terrain is the external
  !  terrain (bilinear, relative to its lowest point in the read window,
  !  zdat):  each external column is interpolated to CM1's terrain-
  !  following levels at that column, Z = h + sigma*(ztop - (h - zdat))/ztop
  !  (MSL), and cm1ext.nc holds the full theta and pi (the nest subtracts
  !  CM1's 3-D base state).  The base-state sounding is the domain mean at
  !  heights above zdat, with the columns continued below their ground
  !  (theta, qv, u, v of the lowest level above it, pi hydrostatic).  In
  !  both cases the pressure below ext_zflat is integrated hydrostatically.
  !
  !  Terrain flattening:  CM1 height z (above ground) is taken from the
  !  external column at height above sea level
  !      Z(z) = z + zbar + (h - zbar)*max(0, 1 - z/ext_zflat)
  !  (h terrain height, zbar its mean over the CM1 domain), so near the
  !  ground the profiles follow the terrain, and above ext_zflat they are
  !  at fixed height.  Pressure above ext_zflat is the external model's;
  !  below, it is integrated hydrostatically down from ext_zflat with the
  !  flattened temperatures.  Vertical velocity is relative to the surfaces
  !  Z = const:  w - (u dZ/dx + v dZ/dy).
  !-----------------------------------------------------------------------

#ifdef MPI
  use mpi
#endif
#ifdef NETCDF
  use netcdf
#endif
#ifdef EXTGRIB
  use eccodes
#endif
  use input
  use constants, only : g,rd,cp,p00,eps,reps,pi,omega,to
  implicit none

  private
  public :: ext_init, ext_write, ext_sfc_land, ext_sfc_soil, ext_terrain_init, ext_terrain_at,  &
            ext_terrain_store, ext_latlon

  logical :: proj_set = .false.   ! setproj has been called (this processor)
  character(len=*), parameter :: extfile = 'cm1ext.nc'
  character(len=*), parameter, public :: ext_sndfile = 'input_sounding_ext'

  ! hydrometeor slots (external data)
  ! (hail, its number, and the graupel and hail volumes:  the NSSL
  ! scheme;  CM1's names for each slot are in hslot)
  integer, parameter :: nh = 14
  integer, parameter :: h_qc=1, h_qr=2, h_qi=3, h_qs=4, h_qg=5,   &
                        h_ni=6, h_nr=7, h_nc=8, h_ns=9, h_ng=10,  &
                        h_qh=11, h_nh=12, h_vg=13, h_vh=14

  integer, parameter :: nlmax = 120, nsoilmax = 20

  ! projection of the external grid (Lambert conformal, spherical earth)
  real(8) :: prad,plat1,plat2,plov,pn,pf,pdx,pdy,px1,py1
  integer :: gnx,gny
  ! read window (global external indices) and its CM1 coordinates
  integer :: ri1,ri2,rj1,rj2,rnx,rny
  real(8) :: xc_idx,yc_idx       ! external (fractional) index of the domain centre
  real, allocatable, dimension(:) :: wxh,wyh

  ! native columns on the window
  integer :: nl
  logical, dimension(nh) :: hhas
  real, allocatable, dimension(:,:)   :: hgt
  real, allocatable, dimension(:,:,:) :: zn,pn_,tn,qvn,un,vn,wn
  real, allocatable, dimension(:,:,:,:) :: qhn

  ! processed (CM1 levels, window) for the current time
  real, allocatable, dimension(:,:,:) :: thc,pic,qvc,uc,vc,wc
  real, allocatable, dimension(:,:,:,:) :: qhc
  real :: zbar
  ! ext_terrain = 1:  height (MSL) of CM1's z = 0;  the first time has been
  ! read (by ext_terrain_init)
  real :: zdat = 0.0
  ! ext_terrain = 1:  the external terrain above zdat (read window), kept
  ! for a moving domain (ext_terrain_at)
  integer :: tnx = 0, tny = 0
  real, allocatable, dimension(:) :: txw,tyw
  real, allocatable, dimension(:,:) :: thw
  logical :: tread = .false.
  ! ext_terrain = 2:  the DEM (ext_dem_file) averaged to CM1's grid spacing
  ! on a ground-fixed grid over the read window (above zdat);  CM1's
  ! terrain is the DEM inside the domain and the external terrain at its
  ! edges (dem_weight)
  integer :: dnx = 0, dny = 0
  real :: dx0 = 0.0, dy0 = 0.0
  real, allocatable, dimension(:,:) :: dhw
  ! ext_terrain = 2:  this processor's terrain at the domain's current
  ! position (ext_terrain_store):  CM1's (ext_zsc) and the external
  ! terrain alone (ext_he), for the vertical remap of the external data
  ! (nest.F, dem_remap)
  logical, public :: ext_dem = .false.
  ! counts the changes of ext_zsc, ext_he (nest.F re-interpolates)
  integer, public :: ext_tver = 0
  real, public, allocatable, dimension(:,:) :: ext_zsc,ext_he
  real, allocatable, dimension(:) :: zcol_h,zcol_f

  ! times
  integer :: nrec
  real(8), allocatable, dimension(:) :: tsec      ! valid time, s since 1970
  character(len=256), allocatable, dimension(:) :: rfile
  integer, allocatable, dimension(:) :: ritime    ! time index within file (WRF)

  ! surface fields (window, all processors)
  logical :: sfchas = .false.
  integer :: nsoil
  real, dimension(nsoilmax) :: sdep
  real, allocatable, dimension(:,:) :: stsk,sland,svg,sznt,smav
  real, allocatable, dimension(:,:,:) :: stsl
  logical :: hasvg=.false.,haszn=.false.,hasmav=.false.,hastsl=.false.
  ! surface fluxes and 2 m fields (first time, processor 0; ext_mavail = 2)
  real, allocatable, dimension(:,:) :: sshf,slhf,spsf,st2,sq2
  logical, dimension(5) :: hasflx = .false.
  character(len=32) :: lutype = 'USGS'
  ! surface fields written to cm1ext.nc (processor 0, ext_write):  the
  ! land/water, land use, moisture availability and roughness of the first
  ! time, and the latest soil temperatures (held when a time has none)
  real, allocatable, dimension(:,:) :: kland,kvg,kmav,kznt
  real, allocatable, dimension(:,:,:) :: ktsl
  integer :: knsoil = 0
  real, dimension(nsoilmax) :: kdep

  CONTAINS

!-----------------------------------------------------------------------
!  Before base:  read the first external time, set the date, fcor, and
!  the nest placement, and write the base-state sounding.
!-----------------------------------------------------------------------

      subroutine ext_init(zh,zf,sigma,sigmaf)

      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
      real, intent(in), dimension(kb:ke) :: sigma
      real, intent(in), dimension(kb:ke+1) :: sigmaf

      integer :: n,k,yy,mo,dd,hh,mi,ss
#ifdef MPI
      integer :: ierr
#endif
      real, dimension(nk) :: zhc
      real, dimension(nk+1) :: zfc

      if( ext_read.ne.1 ) return

#ifndef NETCDF
      if(myid.eq.0) print *,'  ext_read = 1 requires netCDF (-DNETCDF) '
      call stopcm1
#else

      if( ext_terrain.ge.1 )then
        ! the terrain-following levels (height above the ground at zs = 0)
        do k=1,nk
          zhc(k) = sigma(k)
        enddo
        do k=1,nk+1
          zfc(k) = sigmaf(k)
        enddo
      else
        do k=1,nk
          zhc(k) = zh(1,1,k)
        enddo
        do k=1,nk+1
          zfc(k) = zf(1,1,k)
        enddo
      endif

      IF( myid.eq.0 )THEN
        if( .not. tread )then
          print *
          print *,'  ext_read:  external data type = ',trim(ext_type)
          call scan_times()
          call read_time(1,.true.)
          tread = .true.
        endif
        call process(zhc,zfc,.true.)
        call write_sounding(zhc)
        call sec2date(tsec(1),yy,mo,dd,hh,mi,ss)
        year = yy
        month = mo
        day = dd
        hour = hh
        minute = mi
        second = ss
        print *,'  ext_read:  ',nrec,' times;  first = ',yy,mo,dd,hh,mi,ss
        print *,'             last  = ',(tsec(nrec)-tsec(1))/3600.0d0,' h later'
        if( ext_terrain.ge.1 )then
          print *,'             terrain from the external data;  z = 0 at ',zdat,' m MSL'
        else
          print *,'             mean terrain height (flattened to z=0) = ',zbar,' m'
        endif
      ENDIF

#ifdef MPI
      call MPI_BCAST(year  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(month ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(day   ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(hour  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(minute,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(second,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(zbar  ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
#endif

      if( icor.eq.1 )then
        fcor = 2.0*omega*sin(ctrlat*pi/180.0)
        if(myid.eq.0) print *,'  ext_read:  fcor = 2 Omega sin(ctrlat) = ',fcor
      endif

      ! nest placement:  the external data are in CM1 coordinates
      nest_x0 = minx
      nest_y0 = miny
      nest_t0 = 0.0

      call bcast_sfc()

#endif

      end subroutine ext_init

!-----------------------------------------------------------------------
!  ext_terrain = 1 (from init_terrain, before ext_init):  CM1's terrain is
!  the external terrain, bilinear from the external grid, relative to its
!  lowest point in the read window (zdat, m MSL).  Reads the first time.
!-----------------------------------------------------------------------

      subroutine ext_terrain_init(xh,yh,zs)

      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(jb:je) :: yh
      real, intent(inout), dimension(ib:ie,jb:je) :: zs

#ifdef MPI
      integer :: ierr
#endif

#ifndef NETCDF
      if(myid.eq.0) print *,'  ext_read = 1 requires netCDF (-DNETCDF) '
      call stopcm1
#else
      if( myid.eq.0 )then
        print *
        print *,'  ext_read:  external data type = ',trim(ext_type)
        call scan_times()
        call read_time(1,.true.)
        tread = .true.
        zdat = minval(hgt)
        tnx = rnx
        tny = rny
        if( ext_terrain.eq.2 )then
          call dem_read()
          zdat = min( zdat , minval(dhw) )
        endif
        print *,'  ext_terrain = ',ext_terrain,':  CM1 terrain from the external data;  z = 0 at ',zdat,' m MSL'
        print *,'                    (external terrain in the read window:  ',minval(hgt),' to ',maxval(hgt),' m)'
      endif
#ifdef MPI
      call MPI_BCAST(tnx ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(tny ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(zdat,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
#endif
      allocate( txw(tnx), tyw(tny), thw(tnx,tny) )
      if( myid.eq.0 )then
        txw = wxh
        tyw = wyh
        thw = hgt - zdat
      endif
#ifdef MPI
      call MPI_BCAST(txw,tnx    ,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(tyw,tny    ,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(thw,tnx*tny,MPI_REAL,0,MPI_COMM_WORLD,ierr)
#endif
      if( ext_terrain.eq.2 )then
#ifdef MPI
        call MPI_BCAST(dnx,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
        call MPI_BCAST(dny,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
        call MPI_BCAST(dx0,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
        call MPI_BCAST(dy0,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
        if( myid.ne.0 ) allocate( dhw(dnx,dny) )
        call MPI_BCAST(dhw,dnx*dny,MPI_REAL,0,MPI_COMM_WORLD,ierr)
#endif
        dhw = dhw - zdat
        ext_dem = .true.
        allocate( ext_zsc(ib:ie,jb:je), ext_he(ib:ie,jb:je) )
      endif
      call ext_terrain_store(xh,yh,0.0d0,0.0d0,zs)
#endif

      end subroutine ext_terrain_init

!-----------------------------------------------------------------------
!  ext_terrain = 1:  CM1 terrain (above zdat) at every point of this
!  processor (ghost points included), for the domain displaced by
!  (dlx,dly) from its initial position:  bilinear in the external grid;
!  for a moving domain (tmove), cubic (4-point Lagrange, linear at the
!  edges of the external grid):  the terrain moves through the grid, and
!  with bilinear interpolation its sampled shape (the height of a peak,
!  for example) pulses as it passes between external points, which forces
!  waves of its own.  Both reproduce the external values at its points.
!-----------------------------------------------------------------------

      subroutine ext_terrain_at(xh,yh,dlx,dly,zs,he)

      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(jb:je) :: yh
      double precision, intent(in) :: dlx,dly
      real, intent(inout), dimension(ib:ie,jb:je) :: zs
      ! the external terrain alone (ext_terrain = 2:  without the DEM)
      real, intent(out), dimension(ib:ie,jb:je), optional :: he

      integer :: i,j,ii,jj,p,q,ix,jy
      real :: w
      real :: fx,fy
      double precision :: s
      double precision, dimension(4) :: ax,ay

      IF( .not. tmove )THEN

      do j=jb,je
        call locw(tyw,tny,real(yh(j)+dly),jj,fy)
        do i=ib,ie
          call locw(txw,tnx,real(xh(i)+dlx),ii,fx)
          zs(i,j) = max( 0.0 , (1.0-fy)*((1.0-fx)*thw(ii,jj  )+fx*thw(ii+1,jj  ))   &
                              +     fy *((1.0-fx)*thw(ii,jj+1)+fx*thw(ii+1,jj+1)) )
        enddo
      enddo

      ELSE

      do j=jb,je
        call locw(tyw,tny,real(yh(j)+dly),jj,fy)
        call cubw(tyw,tny,jj,fy,ay,jy)
        do i=ib,ie
          call locw(txw,tnx,real(xh(i)+dlx),ii,fx)
          call cubw(txw,tnx,ii,fx,ax,ix)
          s = 0.0d0
          do q=1,4
          do p=1,4
            if( ax(p).ne.0.0d0 .and. ay(q).ne.0.0d0 )  &
              s = s + ay(q)*ax(p)*dble(thw(ix+p-1,jy+q-1))
          enddo
          enddo
          zs(i,j) = max( 0.0 , real(s) )
        enddo
      enddo

      ENDIF

      if( present(he) )then
        do j=jb,je
        do i=ib,ie
          he(i,j) = zs(i,j)
        enddo
        enddo
      endif

      ! ext_terrain = 2:  the DEM inside the domain, blended to the external
      ! terrain over the edges (dem_weight)
      IF( ext_terrain.eq.2 )THEN
        do j=jb,je
        do i=ib,ie
          w = dem_weight(xh(i),yh(j))
          if( w.gt.0.0 )then
            zs(i,j) = max( 0.0 , w*dem_at(real(xh(i)+dlx),real(yh(j)+dly))+(1.0-w)*zs(i,j) )
          endif
        enddo
        enddo
      ENDIF

      end subroutine ext_terrain_at

!-----------------------------------------------------------------------
!  ext_terrain_at at the domain's actual position (the start, or after a
!  step of a moving domain);  with ext_terrain = 2, CM1's terrain and the
!  external terrain alone are kept for the vertical remap of the external
!  data (nest.F)
!-----------------------------------------------------------------------

      subroutine ext_terrain_store(xh,yh,dlx,dly,zs)

      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(jb:je) :: yh
      double precision, intent(in) :: dlx,dly
      real, intent(inout), dimension(ib:ie,jb:je) :: zs
      integer :: i,j

      IF( ext_dem )THEN
        call ext_terrain_at(xh,yh,dlx,dly,zs,ext_he)
        ext_tver = ext_tver+1
        do j=jb,je
        do i=ib,ie
          ext_zsc(i,j) = zs(i,j)
        enddo
        enddo
      ELSE
        call ext_terrain_at(xh,yh,dlx,dly,zs)
      ENDIF

      end subroutine ext_terrain_store

!-----------------------------------------------------------------------
!  ext_terrain = 2:  weight of the DEM at the point (x,y) of the domain:
!  0 at the boundary (the ghost points and the first row of cells, so the
!  boundary values of the external data are on their own terrain), rising
!  as sin**2 to 1 over ext_dem_blend cells (default:  the relaxation zone,
!  nest_nrelax)
!-----------------------------------------------------------------------

      real function dem_weight(x,y)
      real, intent(in) :: x,y
      real, parameter :: hpi = 1.57079632679490
      real :: d
      integer :: nb
      nb = ext_dem_blend
      if( nb.lt.0 ) nb = nest_nrelax
      d = min( (x-minx)/dx , (maxx-x)/dx , (y-miny)/dy , (maxy-y)/dy )
      if( d.le.1.0 )then
        dem_weight = 0.0
      elseif( nb.le.0 .or. d.ge.1.0+float(nb) )then
        dem_weight = 1.0
      else
        dem_weight = sin( hpi*(d-1.0)/float(nb) )**2
      endif
      end function dem_weight

!-----------------------------------------------------------------------
!  ext_terrain = 2:  the DEM grid at the point (x,y) (CM1 coordinates of
!  the initial domain):  bilinear;  for a moving domain cubic (as the
!  external terrain, ext_terrain_at)
!-----------------------------------------------------------------------

      real function dem_at(x,y)
      real, intent(in) :: x,y
      integer :: i,j,p,q
      real :: fx,fy
      double precision :: s
      double precision, dimension(4) :: ax,ay
      call dloc(x,dx0,dx,dnx,i,fx)
      call dloc(y,dy0,dy,dny,j,fy)
      IF( .not. tmove )THEN
        dem_at = (1.0-fy)*((1.0-fx)*dhw(i,j  )+fx*dhw(i+1,j  ))   &
                +     fy *((1.0-fx)*dhw(i,j+1)+fx*dhw(i+1,j+1))
      ELSE
        call dcub(i,fx,dnx,ax)
        call dcub(j,fy,dny,ay)
        s = 0.0d0
        do q=1,4
        do p=1,4
          if( ax(p).ne.0.0d0 .and. ay(q).ne.0.0d0 )  &
            s = s + ay(q)*ax(p)*dble(dhw(i+p-2,j+q-2))
        enddo
        enddo
        dem_at = real(s)
      ENDIF
      end function dem_at

      subroutine dloc(x,x0,d,n,i,f)
      ! uniform grid x0 + (i-1)*d, i = 1..n:  x between points i and i+1
      ! (clamped to the ends), f the weight of point i+1
      real, intent(in) :: x,x0,d
      integer, intent(in) :: n
      integer, intent(out) :: i
      real, intent(out) :: f
      double precision :: r
      r = (dble(x)-dble(x0))/dble(d)
      i = 1 + int(floor(r))
      i = max( 1 , min( n-1 , i ) )
      f = real( max( 0.0d0 , min( 1.0d0 , r-dble(i-1) ) ) )
      end subroutine dloc

      subroutine dcub(i,f,n,a)
      ! cubic Lagrange weights a(1..4) of the points i-1..i+2 of a uniform
      ! grid (as cubw), linear where those do not exist
      integer, intent(in) :: i,n
      real, intent(in) :: f
      double precision, intent(out), dimension(4) :: a
      double precision :: t
      a = 0.0d0
      t = dble(f)
      if( i.ge.2 .and. i+2.le.n .and. f.gt.0.0 .and. f.lt.1.0 )then
        a(1) = -t*(t-1.0d0)*(t-2.0d0)/6.0d0
        a(2) = (t+1.0d0)*(t-1.0d0)*(t-2.0d0)/2.0d0
        a(3) = -(t+1.0d0)*t*(t-2.0d0)/2.0d0
        a(4) = (t+1.0d0)*t*(t-1.0d0)/6.0d0
      else
        a(2) = 1.0d0-t
        a(3) = t
      endif
      end subroutine dcub

!-----------------------------------------------------------------------
!  ext_terrain = 2 (processor 0, after the first external time is read):
!  the DEM (ext_dem_file:  lat, lon, elevation(lat,lon) in m MSL, as
!  written by tools/dem_download.py) averaged over the cells of a grid
!  with CM1's spacing that covers the read window (the projection of the
!  external data;  every DEM point counts in the cell that contains it),
!  then ext_dem_smooth passes of a 1-2-1 filter in x and y.
!-----------------------------------------------------------------------

      subroutine dem_read()

      integer :: ncid,vid,did,nlon,nlat,i,j,ii,jj,j1,nr,nfill,nmiss,n,k
      real(8), allocatable, dimension(:) :: dlat,dlon
      integer(2), allocatable, dimension(:,:) :: e
      real(8), allocatable, dimension(:,:) :: sm
      integer, allocatable, dimension(:,:) :: cnt
      real(8) :: xc,yc,xl,yl,cx,cy,xa,xb,ya,yb,la,lo,lamin,lamax,lomin,lomax,dla,dlo
      real(8) :: r2d
      real, allocatable, dimension(:) :: tmp
      real :: smax,sl
      character(len=*), parameter :: hint = '(tools/dem_download.py;  see README.extdata)'

      r2d = 180.0d0/acos(-1.0d0)
      call ncchk( nf90_open(trim(ext_dem_file),nf90_nowrite,ncid) )
      call ncchk( nf90_inq_dimid(ncid,'lon',did) )
      call ncchk( nf90_inquire_dimension(ncid,did,len=nlon) )
      call ncchk( nf90_inq_dimid(ncid,'lat',did) )
      call ncchk( nf90_inquire_dimension(ncid,did,len=nlat) )
      allocate( dlat(nlat), dlon(nlon) )
      call ncchk( nf90_inq_varid(ncid,'lat',vid) )
      call ncchk( nf90_get_var(ncid,vid,dlat) )
      call ncchk( nf90_inq_varid(ncid,'lon',vid) )
      call ncchk( nf90_get_var(ncid,vid,dlon) )
      dla = abs(dlat(min(2,nlat))-dlat(1))
      dlo = abs(dlon(min(2,nlon))-dlon(1))

      ! the grid:  CM1's spacing, aligned with CM1's scalar points, over the
      ! read window
      dx0 = minx + 0.5*dx + dx*floor( (wxh(1)  -(minx+0.5*dx))/dx )
      dy0 = miny + 0.5*dy + dy*floor( (wyh(1)  -(miny+0.5*dy))/dy )
      dnx = 1 + int( ceiling( (wxh(rnx)-dx0)/dx ) )
      dny = 1 + int( ceiling( (wyh(rny)-dy0)/dy ) )
      print *,'  ext_terrain = 2:  DEM ',trim(ext_dem_file),':  ',nlon,' x ',nlat,' points,  lat ',  &
              real(minval(dlat)),' to ',real(maxval(dlat)),',  lon ',real(minval(dlon)),' to ',real(maxval(dlon))
      print *,'                    terrain grid ',dnx,' x ',dny,' at dx, dy = ',dx,dy,'  (',  &
              4.0e-6*float(dnx)*float(dny),' MB on each processor)'

      ! the read window in latitude and longitude (its edges, as the
      ! projection's lines of constant x or y are not those of lat or lon)
      call lambert(dble(ctrlat),dble(ctrlon),xc,yc)
      cx = 0.5d0*dble(minx+maxx)
      cy = 0.5d0*dble(miny+maxy)
      xa = dble(dx0) - 0.5d0*dble(dx) - cx + xc
      xb = dble(dx0) + (dble(dnx)-0.5d0)*dble(dx) - cx + xc
      ya = dble(dy0) - 0.5d0*dble(dy) - cy + yc
      yb = dble(dy0) + (dble(dny)-0.5d0)*dble(dy) - cy + yc
      lamin = 90.0d0
      lamax = -90.0d0
      lomin = 360.0d0
      lomax = -360.0d0
      do n=0,100
        do k=1,4
          select case(k)
          case(1)
            xl = xa + (xb-xa)*n/100.0d0
            yl = ya
          case(2)
            xl = xa + (xb-xa)*n/100.0d0
            yl = yb
          case(3)
            xl = xa
            yl = ya + (yb-ya)*n/100.0d0
          case(4)
            xl = xb
            yl = ya + (yb-ya)*n/100.0d0
          end select
          call lambert_inv(xl,yl,la,lo)
          lamin = min(lamin,la)
          lamax = max(lamax,la)
          lomin = min(lomin,lo)
          lomax = max(lomax,lo)
        enddo
      enddo
      if( lamin.lt.minval(dlat)-0.5d0*dla .or. lamax.gt.maxval(dlat)+0.5d0*dla .or.  &
          lomin.lt.minval(dlon)-0.5d0*dlo .or. lomax.gt.maxval(dlon)+0.5d0*dlo )then
        print *
        print *,'  ext_terrain = 2:  the DEM does not cover the read window '
        print *,'    needed:  lat ',real(lamin),' to ',real(lamax),',  lon ',real(lomin),' to ',real(lomax)
        print *,'    DEM:     lat ',real(minval(dlat)),' to ',real(maxval(dlat)),',  lon ',  &
                real(minval(dlon)),' to ',real(maxval(dlon))
        print *,'    ',hint
        print *
        call stopcm1
      endif
      print *,'                    read window:  lat ',real(lamin),' to ',real(lamax),',  lon ',real(lomin),' to ',real(lomax)

      ! cell averages, a block of rows at a time
      allocate( sm(dnx,dny), cnt(dnx,dny) )
      sm = 0.0d0
      cnt = 0
      nmiss = 0
      nr = max( 1 , min( nlat , 20000000/max(1,nlon) ) )
      allocate( e(nlon,nr) )
      call ncchk( nf90_inq_varid(ncid,'elevation',vid) )
      j1 = 1
      do while( j1.le.nlat )
        n = min( nr , nlat-j1+1 )
        call ncchk( nf90_get_var(ncid,vid,e(:,1:n),start=(/1,j1/),count=(/nlon,n/)) )
        do jj=1,n
          if( dlat(j1+jj-1).lt.lamin-dla .or. dlat(j1+jj-1).gt.lamax+dla ) cycle
          do ii=1,nlon
            if( dlon(ii).lt.lomin-dlo .or. dlon(ii).gt.lomax+dlo ) cycle
            call lambert(dlat(j1+jj-1),dlon(ii),xl,yl)
            i = 1 + int( floor( (xl-xc+cx - (dble(dx0)-0.5d0*dble(dx)))/dble(dx) ) )
            j = 1 + int( floor( (yl-yc+cy - (dble(dy0)-0.5d0*dble(dy)))/dble(dy) ) )
            if( i.ge.1 .and. i.le.dnx .and. j.ge.1 .and. j.le.dny )then
              cnt(i,j) = cnt(i,j)+1
              ! voids (eg -32768) count as sea level
              if( e(ii,jj).gt.-1000 )then
                sm(i,j) = sm(i,j) + dble(e(ii,jj))
              else
                nmiss = nmiss+1
              endif
            endif
          enddo
        enddo
        j1 = j1+n
      enddo
      call ncchk( nf90_close(ncid) )
      deallocate( e )

      nfill = count( cnt.eq.0 )
      if( nfill.gt.0 )then
        print *
        print *,'  ext_terrain = 2:  ',nfill,' cells of the terrain grid hold no DEM point:  the DEM ',  &
                'is coarser than the grid spacing (DEM spacing ',real(dla),' deg lat, ',real(dlo),' deg lon) '
        print *
        call stopcm1
      endif
      allocate( dhw(dnx,dny) )
      dhw = real( sm/dble(cnt) )
      deallocate( sm, cnt )
      if( nmiss.gt.0 ) print *,'                    ',nmiss,' DEM voids taken as sea level '

      ! smoothing:  1-2-1 in x then in y (the outermost points unchanged)
      allocate( tmp(max(dnx,dny)) )
      do n=1,ext_dem_smooth
        do j=1,dny
          tmp(1:dnx) = dhw(:,j)
          do i=2,dnx-1
            dhw(i,j) = 0.25*(tmp(i-1)+2.0*tmp(i)+tmp(i+1))
          enddo
        enddo
        do i=1,dnx
          tmp(1:dny) = dhw(i,:)
          do j=2,dny-1
            dhw(i,j) = 0.25*(tmp(j-1)+2.0*tmp(j)+tmp(j+1))
          enddo
        enddo
      enddo
      deallocate( tmp )

      smax = 0.0
      do j=2,dny-1
      do i=2,dnx-1
        sl = sqrt( ((dhw(i+1,j)-dhw(i-1,j))/(2.0*dx))**2 + ((dhw(i,j+1)-dhw(i,j-1))/(2.0*dy))**2 )
        smax = max(smax,sl)
      enddo
      enddo
      print *,'                    DEM terrain ',minval(dhw),' to ',maxval(dhw),' m,  ',ext_dem_smooth,  &
              ' smoothing passes,  steepest slope ',real(atan(smax)*r2d),' deg'
      if( atan(smax)*r2d.gt.35.0d0 )  &
        print *,'  ext_terrain = 2:  WARNING:  slopes over 35 deg;  terrain-following levels may be ',  &
                'inaccurate or unstable (increase ext_dem_smooth or dx) '

      end subroutine dem_read

!-----------------------------------------------------------------------
!  Lambert conformal inverse (lambert)
!-----------------------------------------------------------------------

      subroutine lambert_inv(x,y,lat,lon)
      real(8), intent(in) :: x,y
      real(8), intent(out) :: lat,lon
      real(8) :: d2r,rho,th
      d2r = acos(-1.0d0)/180.0d0
      rho = sign(1.0d0,pn)*sqrt(x*x+y*y)
      if( pn.gt.0.0d0 )then
        th = atan2(x,-y)
      else
        th = atan2(-x,y)
      endif
      lat = (2.0d0*atan( (prad*pf/rho)**(1.0d0/pn) ) - 0.5d0*acos(-1.0d0))/d2r
      lon = plov + th/(pn*d2r)
      end subroutine lambert_inv

      subroutine locw(p,n,x,i,w)
      ! p(i) <= x <= p(i+1) (clamped to the ends), w the weight of p(i+1)
      integer, intent(in) :: n
      real, intent(in), dimension(n) :: p
      real, intent(in) :: x
      integer, intent(out) :: i
      real, intent(out) :: w
      i = 1
      do while( i.lt.n-1 .and. p(i+1).lt.x )
        i = i+1
      enddo
      w = max( 0.0 , min( 1.0 , (x-p(i))/(p(i+1)-p(i)) ) )
      end subroutine locw

      subroutine cubw(p,n,i,w,a,i0)
      ! weights a(1..4) of p(i0..i0+3) for the point p(i)+w*(p(i+1)-p(i)):
      ! cubic Lagrange through p(i-1..i+2), linear where those do not exist
      integer, intent(in) :: n,i
      real, intent(in), dimension(n) :: p
      real, intent(in) :: w
      double precision, intent(out), dimension(4) :: a
      integer, intent(out) :: i0
      integer :: m,l
      double precision :: x
      a = 0.0d0
      if( i.ge.2 .and. i+2.le.n .and. w.gt.0.0 .and. w.lt.1.0 )then
        i0 = i-1
        x = dble(p(i)) + dble(w)*(dble(p(i+1))-dble(p(i)))
        do m=1,4
          a(m) = 1.0d0
          do l=1,4
            if( l.ne.m ) a(m) = a(m)*(x-dble(p(i0+l-1)))/(dble(p(i0+m-1))-dble(p(i0+l-1)))
          enddo
        enddo
      else
        i0 = max(1,min(i-1,n-3))
        a(i-i0+1) = 1.0d0-dble(w)
        a(i-i0+2) = dble(w)
      endif
      end subroutine cubw

!-----------------------------------------------------------------------
!  After base:  write cm1ext.nc (all times), as perturbations from th0, pi0
!-----------------------------------------------------------------------

      subroutine ext_write(th0,pi0,qname,nsl)

      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: th0,pi0
      character(len=3), intent(in), dimension(maxq) :: qname
      integer, intent(in) :: nsl
#ifdef MPI
      integer :: ierr
#endif
      integer :: n,k
      real, dimension(nk) :: th0c,pi0c
      real, dimension(nk) :: zhc
      real, dimension(nk+1) :: zfc

      if( ext_read.ne.1 ) return
#ifdef NETCDF
      if( myid.eq.0 )then
        do k=1,nk
          th0c(k) = th0(1,1,k)
          pi0c(k) = pi0(1,1,k)
        enddo
        if( ext_terrain.ge.1 )then
          ! the base state varies with the terrain:  full theta and pi in
          ! the file (nest.F subtracts the base state of each column)
          th0c = 0.0
          pi0c = 0.0
        endif
        if( sfchas )then
          ! surface fields of the first time (as used by init_surface)
          allocate( kland(rnx,rny), kvg(rnx,rny), kmav(rnx,rny), kznt(rnx,rny), ktsl(rnx,rny,nsoilmax) )
          kland = sland
          kvg = svg
          kmav = smav
          kznt = sznt
          ktsl = stsl
          kdep = sdep
          knsoil = 0
          if( hastsl ) knsoil = nsoil
        endif
        call fcreate(th0c,pi0c,qname,nsl)
        call frecord(1,th0c,pi0c,qname,nsl)
        do n=2,nrec
          call read_time(n,.false.)
          call process(zcol_h,zcol_f,.false.)
          if( sfchas .and. nsoil.gt.0 )then
            ! this time has soil temperatures
            call sortsoil()
            ktsl = stsl
            kdep = sdep
            knsoil = nsoil
          endif
          call frecord(n,th0c,pi0c,qname,nsl)
        enddo
        print *,'  ext_read:  wrote ',extfile,' (',nrec,' times)'
        print *
      endif
#ifdef MPI
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)
#endif
#endif

      end subroutine ext_write

!-----------------------------------------------------------------------
!  Times:  one record per GRIB file (HRRR), or per time in each wrfout file
!-----------------------------------------------------------------------

      subroutine scan_times()

      integer :: n,m,nt,ncid,dimid,vid,i
      character(len=19), allocatable, dimension(:) :: tstr
      real(8), allocatable, dimension(:) :: ts
      character(len=256), allocatable, dimension(:) :: fs
      integer, allocatable, dimension(:) :: its
      logical :: ok

      allocate( ts(10000), fs(10000), its(10000) )
      nrec = 0
      do n=1,size(ext_files)
        if( len_trim(ext_files(n)).eq.0 ) cycle
        inquire(file=trim(ext_files(n)),exist=ok)
        if( .not. ok )then
          print *,'  ext_read:  cannot find ',trim(ext_files(n))
          call stopcm1
        endif
        if( trim(ext_type).eq.'hrrr' )then
          nrec = nrec+1
          fs(nrec) = ext_files(n)
          its(nrec) = 1
          ts(nrec) = grib_validtime(ext_files(n))
        elseif( trim(ext_type).eq.'wrf' )then
#ifdef NETCDF
          call ncchk( nf90_open(trim(ext_files(n)),nf90_nowrite,ncid) )
          call ncchk( nf90_inq_dimid(ncid,'Time',dimid) )
          call ncchk( nf90_inquire_dimension(ncid,dimid,len=nt) )
          allocate( tstr(nt) )
          call ncchk( nf90_inq_varid(ncid,'Times',vid) )
          call ncchk( nf90_get_var(ncid,vid,tstr) )
          call ncchk( nf90_close(ncid) )
          do m=1,nt
            nrec = nrec+1
            fs(nrec) = ext_files(n)
            its(nrec) = m
            ts(nrec) = str2sec(tstr(m))
          enddo
          deallocate( tstr )
#endif
        else
          print *,'  ext_read:  ext_type must be hrrr or wrf (got ',trim(ext_type),')'
          call stopcm1
        endif
      enddo
      if( nrec.lt.1 )then
        print *,'  ext_read:  no files in ext_files '
        call stopcm1
      endif
      if( nrec.eq.1 )then
        ! one time:  held constant (the same data again after the end of
        ! the run), so the boundary conditions do not change
        nrec = 2
        fs(2) = fs(1)
        its(2) = its(1)
        ts(2) = ts(1) + max( 3600.0d0 , 3600.0d0*ceiling(dble(timax)/3600.0d0+1.0d0) )
        print *,'  ext_read:  one time:  held constant (boundary conditions do not change) '
      endif
      do n=2,nrec
        if( ts(n).le.ts(n-1) )then
          print *,'  ext_read:  times must increase (list ext_files in time order): ',trim(fs(n))
          call stopcm1
        endif
      enddo
      allocate( tsec(nrec), rfile(nrec), ritime(nrec) )
      tsec = ts(1:nrec)
      rfile = fs(1:nrec)
      ritime = its(1:nrec)
      deallocate( ts, fs, its )

      end subroutine scan_times

!-----------------------------------------------------------------------

      subroutine read_time(n,first)
      integer, intent(in) :: n
      logical, intent(in) :: first

      print *,'  ext_read:  reading ',trim(rfile(n)),'  (t = ',tsec(n)-tsec(1),' s)'
      if( trim(ext_type).eq.'hrrr' )then
        call grib_read(rfile(n),first)
      else
        call wrf_read(rfile(n),ritime(n),first)
      endif

      end subroutine read_time

!-----------------------------------------------------------------------
!  Grid:  window of external points covering the CM1 domain (+ghosts)
!-----------------------------------------------------------------------

      subroutine set_window()

      real(8) :: xc,yc,hx,hy,tr,ew,ee,es,en
      integer :: i,j,mg

      ! centre of the CM1 domain in external grid indices
      call lambert(dble(ctrlat),dble(ctrlon),xc,yc)
      xc_idx = 1.0d0 + (xc-px1)/pdx
      yc_idx = 1.0d0 + (yc-py1)/pdy

      ! half widths (m), including ghost points, plus margin of 3 points
      mg = 3
      hx = 0.5d0*dble(maxx-minx) + dble(ngxy+2)*dble(dx)
      hy = 0.5d0*dble(maxy-miny) + dble(ngxy+2)*dble(dy)
      ri1 = floor( xc_idx - hx/pdx ) - mg
      ri2 = ceiling( xc_idx + hx/pdx ) + mg
      rj1 = floor( yc_idx - hy/pdy ) - mg
      rj2 = ceiling( yc_idx + hy/pdy ) + mg
      if( ri1.lt.1 .or. rj1.lt.1 .or. ri2.gt.gnx .or. rj2.gt.gny )then
        print *,'  ext_read:  the CM1 domain is not inside the external grid '
        print *,'    window i,j = ',ri1,ri2,rj1,rj2,'  grid = ',gnx,gny
        call stopcm1
      endif

      ! a moving domain (umove,vmove, automove):  extend the window by the
      ! distance moved at constant umove,vmove (over the run, up to the
      ! last external time), and by ext_margin on every side
      tr = 0.0d0
      if( imove.eq.1 .and. automove.eq.0 ) tr = min( dble(timax) , tsec(nrec)-tsec(1) )
      ew = dble(max(0.0,ext_margin)) + max(0.0d0,-dble(umove)*tr)
      ee = dble(max(0.0,ext_margin)) + max(0.0d0, dble(umove)*tr)
      es = dble(max(0.0,ext_margin)) + max(0.0d0,-dble(vmove)*tr)
      en = dble(max(0.0,ext_margin)) + max(0.0d0, dble(vmove)*tr)
      if( ew+ee+es+en.gt.0.0d0 )then
        i = ri1
        ri1 = max( 1 , ri1 - ceiling(ew/pdx) )
        j = ri2
        ri2 = min( gnx , ri2 + ceiling(ee/pdx) )
        if( ri1.ne.i-ceiling(ew/pdx) .or. ri2.ne.j+ceiling(ee/pdx) )  &
          print *,'  ext_read:  note:  the moving-domain margin is cut off by the external grid (x)'
        i = rj1
        rj1 = max( 1 , rj1 - ceiling(es/pdy) )
        j = rj2
        rj2 = min( gny , rj2 + ceiling(en/pdy) )
        if( rj1.ne.i-ceiling(es/pdy) .or. rj2.ne.j+ceiling(en/pdy) )  &
          print *,'  ext_read:  note:  the moving-domain margin is cut off by the external grid (y)'
        print *,'  ext_read:  moving domain:  window extended by ',ew,ee,' m (west, east), ',es,en,' m (south, north)'
      elseif( imove.eq.1 .and. automove.ne.0 )then
        print *,'  ext_read:  WARNING:  automove with ext_margin = 0:  the domain can only move about ',  &
                mg,' external grid points before the run stops '
      endif
      rnx = ri2-ri1+1
      rny = rj2-rj1+1
      allocate( wxh(rnx), wyh(rny) )
      do i=1,rnx
        wxh(i) = 0.5*(minx+maxx) + real( (dble(ri1+i-1)-xc_idx)*pdx )
      enddo
      do j=1,rny
        wyh(j) = 0.5*(miny+maxy) + real( (dble(rj1+j-1)-yc_idx)*pdy )
      enddo
      print *,'  ext_read:  external grid ',gnx,' x ',gny,',  dx = ',pdx,' m'
      print *,'             domain centre at external index ',xc_idx,yc_idx
      print *,'             window i = ',ri1,ri2,',  j = ',rj1,rj2

      end subroutine set_window

!-----------------------------------------------------------------------
!  Lambert conformal (spherical) forward projection, after Snyder (1987)
!-----------------------------------------------------------------------

      subroutine setproj(lat1,lat2,lov,rad,dxm,dym,la1,lo1)
      real(8), intent(in) :: lat1,lat2,lov,rad,dxm,dym,la1,lo1
      real(8) :: d2r,p1,p2
      d2r = acos(-1.0d0)/180.0d0
      plat1 = lat1
      plat2 = lat2
      plov = lov
      prad = rad
      pdx = dxm
      pdy = dym
      p1 = lat1*d2r
      p2 = lat2*d2r
      if( abs(lat1-lat2).lt.1.0d-6 )then
        pn = sin(p1)
      else
        pn = log(cos(p1)/cos(p2))/log(tan(0.25d0*acos(-1.0d0)+0.5d0*p2)/tan(0.25d0*acos(-1.0d0)+0.5d0*p1))
      endif
      pf = cos(p1)*tan(0.25d0*acos(-1.0d0)+0.5d0*p1)**pn/pn
      px1 = 0.0d0
      py1 = 0.0d0
      call lambert(la1,lo1,px1,py1)
      proj_set = .true.
      end subroutine setproj

!-----------------------------------------------------------------------
!  Latitude, longitude of CM1 coordinates x,y (m;  the domain at t = 0,
!  centred at ctrlat,ctrlon).  ok = .false. if the projection is not set
!  (on processors other than the reading one, or without ext_read).

      subroutine ext_latlon(x,y,lat,lon,ok)
      real(8), intent(in) :: x,y
      real(8), intent(out) :: lat,lon
      logical, intent(out) :: ok
      real(8) :: xc,yc
      lat = 0.0d0
      lon = 0.0d0
      ok = proj_set
      if( .not. ok ) return
      call lambert(dble(ctrlat),dble(ctrlon),xc,yc)
      call lambert_inv(x-0.5d0*dble(minx+maxx)+xc,y-0.5d0*dble(miny+maxy)+yc,lat,lon)
      end subroutine ext_latlon

      subroutine lambert(lat,lon,x,y)
      real(8), intent(in) :: lat,lon
      real(8), intent(out) :: x,y
      real(8) :: d2r,rho,dl,qp
      d2r = acos(-1.0d0)/180.0d0
      qp = 0.25d0*acos(-1.0d0)
      rho = prad*pf/tan(qp+0.5d0*lat*d2r)**pn
      dl = lon-plov
      dl = dl - 360.0d0*nint(dl/360.0d0)
      x = rho*sin(pn*dl*d2r)
      y = -rho*cos(pn*dl*d2r)
      end subroutine lambert

!-----------------------------------------------------------------------
!  Allocate the native arrays (window) once the levels are known
!-----------------------------------------------------------------------

      subroutine alloc_native()
      if( allocated(zn) ) return
      allocate( hgt(rnx,rny) )
      allocate( zn(rnx,rny,nlmax), pn_(rnx,rny,nlmax), tn(rnx,rny,nlmax), qvn(rnx,rny,nlmax) )
      allocate( un(rnx,rny,nlmax), vn(rnx,rny,nlmax), wn(rnx,rny,nlmax), qhn(rnx,rny,nlmax,nh) )
      allocate( thc(rnx,rny,nk), pic(rnx,rny,nk), qvc(rnx,rny,nk), uc(rnx,rny,nk), vc(rnx,rny,nk) )
      allocate( wc(rnx,rny,nk+1), qhc(rnx,rny,nk,nh) )
      allocate( stsk(rnx,rny), sland(rnx,rny), svg(rnx,rny), sznt(rnx,rny), smav(rnx,rny) )
      allocate( stsl(rnx,rny,nsoilmax) )
      allocate( sshf(rnx,rny), slhf(rnx,rny), spsf(rnx,rny), st2(rnx,rny), sq2(rnx,rny) )
      end subroutine alloc_native

!-----------------------------------------------------------------------
!  HRRR GRIB2 (wrfnat):  fields are matched by discipline/category/number
!-----------------------------------------------------------------------

      real(8) function grib_validtime(fname)
      character(len=*), intent(in) :: fname
#ifdef EXTGRIB
      integer :: ifile,igrib,iret,vd,vt
      call codes_open_file(ifile,trim(fname),'r')
      call codes_grib_new_from_file(ifile,igrib,iret)
      if( iret.ne.CODES_SUCCESS )then
        print *,'  ext_read:  cannot read GRIB file ',trim(fname)
        call stopcm1
      endif
      call codes_get(igrib,'validityDate',vd)
      call codes_get(igrib,'validityTime',vt)
      call codes_release(igrib)
      call codes_close_file(ifile)
      grib_validtime = date2sec(vd/10000,mod(vd/100,100),mod(vd,100),vt/100,mod(vt,100),0)
#else
      print *,'  ext_type = hrrr requires CM1 built with -DEXTGRIB (ecCodes)'
      call stopcm1
      grib_validtime = 0.0d0
#endif
      end function grib_validtime

      subroutine grib_read(fname,first)
      character(len=*), intent(in) :: fname
      logical, intent(in) :: first
#ifdef EXTGRIB
      integer :: ifile,igrib,iret,disc,cat,num,lev,nxg,nyg,i,j,l,ii,jj,sf,sv,jpos,ires
      character(len=32) :: tlev,gtype
      real(8) :: la1,lo1,lov,lat1,lat2,dxm,dym,rad,dep
      real(4), allocatable, dimension(:) :: vals
      real, allocatable, dimension(:,:) :: f2
      logical :: got3d(20)
      integer :: slot

      call codes_open_file(ifile,trim(fname),'r')
      got3d = .false.
      nl = 0
      nsoil = 0
      hhas = .false.
      if( allocated(wxh) ) allocate( f2(rnx,rny), vals(gnx*gny) )
      do
        call codes_grib_new_from_file(ifile,igrib,iret)
        if( iret.eq.CODES_END_OF_FILE ) exit
        if( iret.ne.CODES_SUCCESS )then
          print *,'  ext_read:  GRIB read error in ',trim(fname)
          call stopcm1
        endif
        call codes_get(igrib,'gridType',gtype)
        call codes_get(igrib,'Nx',nxg)
        call codes_get(igrib,'Ny',nyg)
        if( .not. allocated(wxh) )then
          if( trim(gtype).ne.'lambert' )then
            print *,'  ext_read:  only Lambert conformal GRIB grids are supported (got ',trim(gtype),')'
            call stopcm1
          endif
          call codes_get(igrib,'latitudeOfFirstGridPointInDegrees',la1)
          call codes_get(igrib,'longitudeOfFirstGridPointInDegrees',lo1)
          call codes_get(igrib,'LoVInDegrees',lov)
          call codes_get(igrib,'Latin1InDegrees',lat1)
          call codes_get(igrib,'Latin2InDegrees',lat2)
          call codes_get(igrib,'DxInMetres',dxm)
          call codes_get(igrib,'DyInMetres',dym)
          call codes_get(igrib,'jScansPositively',jpos)
          call codes_get(igrib,'resolutionAndComponentFlags',ires)
          if( jpos.ne.1 )then
            print *,'  ext_read:  GRIB grids must scan south to north '
            call stopcm1
          endif
          if( iand(ires,8).eq.0 )then
            print *,'  ext_read:  GRIB winds must be grid relative '
            call stopcm1
          endif
          rad = 6371229.0d0
          gnx = nxg
          gny = nyg
          call setproj(lat1,lat2,lov,rad,dxm,dym,la1,lo1)
          call set_window()
          call alloc_native()
          allocate( f2(rnx,rny), vals(gnx*gny) )
        endif
        if( nxg.ne.gnx .or. nyg.ne.gny )then
          print *,'  ext_read:  all GRIB messages must be on the same grid '
          call stopcm1
        endif
        call codes_get(igrib,'discipline',disc)
        call codes_get(igrib,'parameterCategory',cat)
        call codes_get(igrib,'parameterNumber',num)
        call codes_get(igrib,'typeOfLevel',tlev)
        call codes_get(igrib,'level',lev)

        slot = 0
        if( trim(tlev).eq.'hybrid' )then
          if( disc.eq.0 .and. cat.eq.3 .and. num.eq. 0 ) slot = 1    ! PRES
          if( disc.eq.0 .and. cat.eq.3 .and. num.eq. 5 ) slot = 2    ! HGT
          if( disc.eq.0 .and. cat.eq.0 .and. num.eq. 0 ) slot = 3    ! TMP
          if( disc.eq.0 .and. cat.eq.1 .and. num.eq. 0 ) slot = 4    ! SPFH
          if( disc.eq.0 .and. cat.eq.2 .and. num.eq. 2 ) slot = 5    ! UGRD
          if( disc.eq.0 .and. cat.eq.2 .and. num.eq. 3 ) slot = 6    ! VGRD
          if( disc.eq.0 .and. cat.eq.2 .and. num.eq. 8 ) slot = 7    ! VVEL (omega)
          if( disc.eq.0 .and. cat.eq.1 .and. num.eq.22 ) slot = 10+h_qc  ! CLMR
          if( disc.eq.0 .and. cat.eq.1 .and. num.eq.24 ) slot = 10+h_qr  ! RWMR
          if( disc.eq.0 .and. cat.eq.1 .and. num.eq.82 ) slot = 10+h_qi  ! CIMIXR
          if( disc.eq.0 .and. cat.eq.1 .and. num.eq.25 ) slot = 10+h_qs  ! SNMR
          if( disc.eq.0 .and. cat.eq.1 .and. num.eq.32 ) slot = 10+h_qg  ! GRLE
          if( disc.eq.0 .and. cat.eq.6 .and. num.eq.29 ) slot = 10+h_ni  ! NCCICE
          if( disc.eq.0 .and. cat.eq.1 .and. num.eq.100) slot = 10+h_nr  ! SPNCR
          if( disc.eq.0 .and. cat.eq.6 .and. num.eq.28 ) slot = 10+h_nc  ! NCONCD
          if( slot.gt.0 )then
            if( lev.lt.1 .or. lev.gt.nlmax )then
              print *,'  ext_read:  too many hybrid levels ',lev
              call stopcm1
            endif
            nl = max(nl,lev)
          endif
        elseif( trim(tlev).eq.'surface' )then
          if( disc.eq.0 .and. cat.eq.3 .and. num.eq.5 ) slot = 31    ! terrain
          if( disc.eq.0 .and. cat.eq.0 .and. num.eq.0 ) slot = 32    ! skin T
          if( disc.eq.2 .and. cat.eq.0 .and. num.eq.0 ) slot = 33    ! land mask
          if( disc.eq.2 .and. cat.eq.0 .and. num.eq.1 ) slot = 34    ! roughness
          if( disc.eq.2 .and. cat.eq.0 .and. num.eq.198) slot = 35   ! vegetation type
          if( disc.eq.0 .and. cat.eq.0 .and. num.eq.11 ) slot = 38   ! SHTFL (W/m2, up)
          if( disc.eq.0 .and. cat.eq.0 .and. num.eq.10 ) slot = 39   ! LHTFL (W/m2, up)
          if( disc.eq.0 .and. cat.eq.3 .and. num.eq.0  ) slot = 40   ! surface pressure
        elseif( trim(tlev).eq.'heightAboveGround' .and. lev.eq.2 )then
          if( disc.eq.0 .and. cat.eq.0 .and. num.eq.0  ) slot = 41   ! 2 m TMP
          if( disc.eq.0 .and. cat.eq.1 .and. num.eq.0  ) slot = 42   ! 2 m SPFH
        elseif( trim(tlev).eq.'depthBelowLand' .or. trim(tlev).eq.'depthBelowLandLayer' )then
          if( disc.eq.2 .and. cat.eq.0 .and. num.eq.194) slot = 36   ! moisture availability
          if( disc.eq.2 .and. cat.eq.0 .and. num.eq.2  ) slot = 37   ! soil temperature
        endif

        if( slot.gt.0 )then
          call codes_get(igrib,'values',vals)
          do j=1,rny
          do i=1,rnx
            f2(i,j) = vals( (ri1+i-1) + (rj1+j-2)*gnx )
          enddo
          enddo
          select case( slot )
            case( 1 )
              pn_(:,:,lev) = f2
            case( 2 )
              zn(:,:,lev) = f2
            case( 3 )
              tn(:,:,lev) = f2
            case( 4 )
              qvn(:,:,lev) = f2
            case( 5 )
              un(:,:,lev) = f2
            case( 6 )
              vn(:,:,lev) = f2
            case( 7 )
              wn(:,:,lev) = f2
            case( 11:20 )
              qhn(:,:,lev,slot-10) = f2
              hhas(slot-10) = .true.
            case( 31 )
              hgt = f2
            case( 32 )
              stsk = f2
            case( 33 )
              sland = f2
            case( 34 )
              sznt = f2
              haszn = .true.
            case( 35 )
              svg = f2
              hasvg = .true.
            case( 36 )
              smav = 0.01*f2
              hasmav = .true.
            case( 37 )
              call codes_get(igrib,'scaleFactorOfFirstFixedSurface',sf)
              call codes_get(igrib,'scaledValueOfFirstFixedSurface',sv)
              dep = dble(sv)*10.0d0**(-sf)
              nsoil = nsoil+1
              if( nsoil.gt.nsoilmax )then
                print *,'  ext_read:  too many soil levels '
                call stopcm1
              endif
              sdep(nsoil) = real(dep)
              stsl(:,:,nsoil) = f2
              hastsl = .true.
            case( 38 )
              sshf = f2
            case( 39 )
              slhf = f2
            case( 40 )
              spsf = f2
            case( 41 )
              st2 = f2
            case( 42 )
              sq2 = max(0.0,f2)/(1.0-max(0.0,f2))
          end select
          if( slot.le.7 ) got3d(slot) = .true.
          if( slot.ge.38 .and. slot.le.42 ) hasflx(slot-37) = .true.
          if( slot.eq.31 ) got3d(8) = .true.
        endif
        call codes_release(igrib)
      enddo
      call codes_close_file(ifile)
      deallocate( vals, f2 )

      do i=1,8
        if( .not. got3d(i) )then
          print *,'  ext_read:  ',trim(fname),' lacks a needed field (PRES,HGT,TMP,SPFH,UGRD,VGRD,VVEL, surface HGT): ',i
          call stopcm1
        endif
      enddo

      ! convert:  theta, mixing ratio, w (m/s) from omega
      do l=1,nl
      do j=1,rny
      do i=1,rnx
        qvn(i,j,l) = max(0.0,qvn(i,j,l))/(1.0-max(0.0,qvn(i,j,l)))
        wn(i,j,l) = -wn(i,j,l)*rd*tn(i,j,l)*(1.0+qvn(i,j,l)*reps)/(1.0+qvn(i,j,l))/(pn_(i,j,l)*g)
        tn(i,j,l) = tn(i,j,l)*(p00/pn_(i,j,l))**(rd/cp)
      enddo
      enddo
      enddo
      if( first )then
        sfchas = .true.
        lutype = 'IGBP'
        ! land mask: 1 land, 0 water  ->  xland 1 or 2
        sland = merge(1.0,2.0,sland.ge.0.5)
        if( nsoil.gt.0 ) call sortsoil()
        if( ext_mavail.eq.2 ) call flux_mavail()
      endif
#else
      print *,'  ext_type = hrrr requires CM1 built with -DEXTGRIB (ecCodes)'
      call stopcm1
#endif
      end subroutine grib_read

!-----------------------------------------------------------------------
!  WRF (wrfout netCDF)
!-----------------------------------------------------------------------

      subroutine wrf_read(fname,it,first)
      character(len=*), intent(in) :: fname
      integer, intent(in) :: it
      logical, intent(in) :: first
#ifdef NETCDF
      integer :: ncid,vid,dimid,mp,nz,i,j,l,stat
      real :: t1,t2,sl,dxw,dyw,xl1(1),xo1(1)
      real, allocatable, dimension(:,:,:) :: a,b,s
      real, allocatable, dimension(:) :: zs

      call ncchk( nf90_open(trim(fname),nf90_nowrite,ncid) )
      if( .not. allocated(wxh) )then
        ! (global attributes;  or scalar variables, as in DART output)
        mp = nint(wscalar(ncid,'MAP_PROJ'))
        if( mp.ne.1 )then
          print *,'  ext_read:  only Lambert conformal WRF grids (MAP_PROJ=1) are supported (got ',mp,')'
          call stopcm1
        endif
        t1  = wscalar(ncid,'TRUELAT1')
        t2  = wscalar(ncid,'TRUELAT2')
        sl  = wscalar(ncid,'STAND_LON')
        dxw = wscalar(ncid,'DX')
        dyw = wscalar(ncid,'DY')
        call ncchk( nf90_inq_dimid(ncid,'west_east',dimid) )
        call ncchk( nf90_inquire_dimension(ncid,dimid,len=gnx) )
        call ncchk( nf90_inq_dimid(ncid,'south_north',dimid) )
        call ncchk( nf90_inquire_dimension(ncid,dimid,len=gny) )
        call wget1(ncid,'XLAT',xl1)
        call wget1(ncid,'XLONG',xo1)
        call setproj(dble(t1),dble(t2),dble(sl),6370000.0d0,dble(dxw),dble(dyw),dble(xl1(1)),dble(xo1(1)))
        call set_window()
        call alloc_native()
      endif
      call ncchk( nf90_inq_dimid(ncid,'bottom_top',dimid) )
      call ncchk( nf90_inquire_dimension(ncid,dimid,len=nz) )
      if( nz.gt.nlmax )then
        print *,'  ext_read:  too many WRF levels ',nz
        call stopcm1
      endif
      nl = nz

      allocate( a(rnx+1,rny+1,nz+1), b(rnx+1,rny+1,nz+1) )
      ! heights of mass levels (MSL), from the geopotential on w levels
      call wget(ncid,'PH' ,it,rnx,rny,nz+1,a)
      call wget(ncid,'PHB',it,rnx,rny,nz+1,b)
      do l=1,nz
        zn(:,:,l) = 0.5*( (a(1:rnx,1:rny,l)+b(1:rnx,1:rny,l)) + (a(1:rnx,1:rny,l+1)+b(1:rnx,1:rny,l+1)) )/g
      enddo
      call wget(ncid,'W',it,rnx,rny,nz+1,a)
      do l=1,nz
        wn(:,:,l) = 0.5*( a(1:rnx,1:rny,l) + a(1:rnx,1:rny,l+1) )
      enddo
      call wget(ncid,'T',it,rnx,rny,nz,a)
      tn(:,:,1:nz) = a(1:rnx,1:rny,1:nz)+300.0
      call wget(ncid,'QVAPOR',it,rnx,rny,nz,a)
      qvn(:,:,1:nz) = max(0.0,a(1:rnx,1:rny,1:nz))
      call wget(ncid,'HGT',it,rnx,rny,1,a)
      hgt = a(1:rnx,1:rny,1)
      if( nf90_inq_varid(ncid,'P',vid).eq.nf90_noerr .and.   &
          nf90_inq_varid(ncid,'PB',vid).eq.nf90_noerr )then
        call wget(ncid,'P' ,it,rnx,rny,nz,a)
        call wget(ncid,'PB',it,rnx,rny,nz,b)
        pn_(:,:,1:nz) = a(1:rnx,1:rny,1:nz)+b(1:rnx,1:rny,1:nz)
      else
        ! no P, PB (DART output):  hydrostatic from PSFC on the heights
        ! of the mass levels
        if( first ) print *,'  ext_read:  no P, PB:  pressure hydrostatic from PSFC '
        call wget(ncid,'PSFC',it,rnx,rny,1,a)
        call hydro_p(nz,a(1:rnx,1:rny,1))
      endif
      ! staggered winds -> mass points
      call wget(ncid,'U',it,rnx+1,rny,nz,a)
      un(:,:,1:nz) = 0.5*( a(1:rnx,1:rny,1:nz) + a(2:rnx+1,1:rny,1:nz) )
      call wget(ncid,'V',it,rnx,rny+1,nz,a)
      vn(:,:,1:nz) = 0.5*( a(1:rnx,1:rny,1:nz) + a(1:rnx,2:rny+1,1:nz) )
      hhas = .false.
      call wq(ncid,'QCLOUD',h_qc)
      call wq(ncid,'QRAIN',h_qr)
      call wq(ncid,'QICE',h_qi)
      call wq(ncid,'QSNOW',h_qs)
      call wq(ncid,'QGRAUP',h_qg)
      call wq(ncid,'QNICE',h_ni)
      call wq(ncid,'QNRAIN',h_nr)
      call wq(ncid,'QNCLOUD',h_nc)
      if( .not. hhas(h_nc) ) call wq(ncid,'QNDROP',h_nc)
      call wq(ncid,'QNSNOW',h_ns)
      call wq(ncid,'QNGRAUPEL',h_ng)
      call wq(ncid,'QHAIL',h_qh)
      call wq(ncid,'QNHAIL',h_nh)
      call wq(ncid,'QVGRAUPEL',h_vg)
      call wq(ncid,'QVHAIL',h_vh)

      ! skin temperature (every time; the soil temperatures below too;
      ! the 2 m temperature if there is no TSK)
      if( nf90_inq_varid(ncid,'TSK',vid).eq.nf90_noerr )then
        call wget(ncid,'TSK',it,rnx,rny,1,a)
      else
        if( first ) print *,'  ext_read:  no TSK:  skin temperature = T2 '
        call wget(ncid,'T2',it,rnx,rny,1,a)
      endif
      stsk = a(1:rnx,1:rny,1)
      if( first )then
        sfchas = .true.
        call wget(ncid,'XLAND',it,rnx,rny,1,a)
        sland = a(1:rnx,1:rny,1)
        hasvg = ( nf90_inq_varid(ncid,'LU_INDEX',vid).eq.nf90_noerr )
        if( hasvg )then
          call wget(ncid,'LU_INDEX',it,rnx,rny,1,a)
          svg = a(1:rnx,1:rny,1)
          lutype = 'USGS'
          stat = nf90_get_att(ncid,nf90_global,'MMINLU',lutype)
          if( index(lutype,'MODIS').gt.0 .or. index(lutype,'IGBP').gt.0 ) lutype = 'IGBP'
        endif
        haszn = ( nf90_inq_varid(ncid,'ZNT',vid).eq.nf90_noerr )
        if( haszn )then
          call wget(ncid,'ZNT',it,rnx,rny,1,a)
          sznt = a(1:rnx,1:rny,1)
        endif
        hasmav = ( nf90_inq_varid(ncid,'MAVAIL',vid).eq.nf90_noerr )
        if( hasmav )then
          call wget(ncid,'MAVAIL',it,rnx,rny,1,a)
          smav = a(1:rnx,1:rny,1)
        elseif( nf90_inq_varid(ncid,'SMOIS',vid).eq.nf90_noerr )then
          ! moisture availability from top-layer soil moisture (generic
          ! wilting point 0.10 and reference 0.30 m3/m3)
          call wget(ncid,'SMOIS',it,rnx,rny,1,a)
          smav = max(0.0,min(1.0,(a(1:rnx,1:rny,1)-0.10)/0.20))
          hasmav = .true.
        endif
        if( ext_mavail.eq.2 )then
          call wsfc('HFX',sshf,1)
          call wsfc('LH',slhf,2)
          call wsfc('PSFC',spsf,3)
          call wsfc('T2',st2,4)
          call wsfc('Q2',sq2,5)
          call flux_mavail()
        endif
        hastsl = ( nf90_inq_varid(ncid,'TSLB',vid).eq.nf90_noerr )
        stat = nf90_inq_dimid(ncid,'soil_layers_stag',dimid)
        hastsl = hastsl .and. ( stat.eq.nf90_noerr )
      endif
      if( sfchas .and. hastsl )then
        ! soil temperatures (every time)
        call ncchk( nf90_inq_dimid(ncid,'soil_layers_stag',dimid) )
        call ncchk( nf90_inquire_dimension(ncid,dimid,len=nsoil) )
        nsoil = min(nsoil,nsoilmax)
        allocate( s(rnx,rny,nsoil), zs(nsoil) )
        call ncchk( nf90_inq_varid(ncid,'TSLB',vid) )
        call ncchk( nf90_get_var(ncid,vid,s,start=(/ri1,rj1,1,it/),count=(/rnx,rny,nsoil,1/)) )
        stsl(:,:,1:nsoil) = s
        call ncchk( nf90_inq_varid(ncid,'ZS',vid) )
        call ncchk( nf90_get_var(ncid,vid,zs,start=(/1,it/),count=(/nsoil,1/)) )
        sdep(1:nsoil) = zs
        deallocate( s, zs )
        call sortsoil()
      endif
      deallocate( a, b )
      call ncchk( nf90_close(ncid) )

      contains

        subroutine wsfc(name,s,n)
        character(len=*), intent(in) :: name
        real, dimension(rnx,rny), intent(out) :: s
        integer, intent(in) :: n
        hasflx(n) = ( nf90_inq_varid(ncid,name,vid).eq.nf90_noerr )
        if( hasflx(n) )then
          call wget(ncid,name,it,rnx,rny,1,a)
          s = a(1:rnx,1:rny,1)
        endif
        end subroutine wsfc

        subroutine hydro_p(nz,psfc)
        ! ln p from the ground up:  each layer with the mean virtual
        ! temperature of its ends (two passes for T at the new level)
        integer, intent(in) :: nz
        real, intent(in), dimension(rnx,rny) :: psfc
        integer :: i,j,l,it2
        real :: zb,pb,tvb,pt,tvt
        do j=1,rny
        do i=1,rnx
          zb = hgt(i,j)
          pb = psfc(i,j)
          tvb = tn(i,j,1)*(pb/p00)**(rd/cp)*(1.0+reps*qvn(i,j,1))/(1.0+qvn(i,j,1))
          do l=1,nz
            pt = pb
            do it2=1,2
              tvt = tn(i,j,l)*(pt/p00)**(rd/cp)*(1.0+reps*qvn(i,j,l))/(1.0+qvn(i,j,l))
              pt = pb*exp(-g*(zn(i,j,l)-zb)/(rd*0.5*(tvb+tvt)))
            enddo
            tvt = tn(i,j,l)*(pt/p00)**(rd/cp)*(1.0+reps*qvn(i,j,l))/(1.0+qvn(i,j,l))
            pn_(i,j,l) = pt
            zb = zn(i,j,l)
            pb = pt
            tvb = tvt
          enddo
        enddo
        enddo
        end subroutine hydro_p

        subroutine wq(ncid,name,h)
        integer, intent(in) :: ncid,h
        character(len=*), intent(in) :: name
        integer :: vid
        if( nf90_inq_varid(ncid,name,vid).eq.nf90_noerr )then
          call wget(ncid,name,it,rnx,rny,nz,a)
          qhn(:,:,1:nz,h) = max(0.0,a(1:rnx,1:rny,1:nz))
          hhas(h) = .true.
        endif
        end subroutine wq

#endif
      end subroutine wrf_read

#ifdef NETCDF
      real function wscalar(ncid,name)
      ! a WRF global attribute, or a scalar variable of that name
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer :: vid
      real :: v
      if( nf90_get_att(ncid,nf90_global,name,wscalar).eq.nf90_noerr ) return
      call ncchk( nf90_inq_varid(ncid,name,vid) )
      call ncchk( nf90_get_var(ncid,vid,v) )
      wscalar = v
      end function wscalar

      subroutine wget1(ncid,name,a)
      ! the first element (with or without the Time dimension)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      real, intent(out), dimension(1) :: a
      integer :: vid,nd
      integer, dimension(4) :: one = 1
      call ncchk( nf90_inq_varid(ncid,name,vid) )
      call ncchk( nf90_inquire_variable(ncid,vid,ndims=nd) )
      call ncchk( nf90_get_var(ncid,vid,a,start=one(1:nd),count=one(1:nd)) )
      end subroutine wget1

      subroutine wget(ncid,name,it,n1,n2,n3,a)
      ! a 2-D (n3 = 1) or 3-D field, with or without the Time dimension
      ! (DART output:  the base-state fields have none)
      integer, intent(in) :: ncid,it,n1,n2,n3
      character(len=*), intent(in) :: name
      real, intent(inout), dimension(:,:,:) :: a
      integer :: vid,nd
      integer, dimension(4) :: dids
      character(len=32) :: dname
      logical :: hast
      call ncchk( nf90_inq_varid(ncid,name,vid) )
      call ncchk( nf90_inquire_variable(ncid,vid,ndims=nd,dimids=dids) )
      call ncchk( nf90_inquire_dimension(ncid,dids(nd),name=dname) )
      hast = ( trim(dname).eq.'Time' )
      if( n3.gt.1 )then
        if( hast )then
          call ncchk( nf90_get_var(ncid,vid,a(1:n1,1:n2,1:n3),start=(/ri1,rj1,1,it/),count=(/n1,n2,n3,1/)) )
        else
          call ncchk( nf90_get_var(ncid,vid,a(1:n1,1:n2,1:n3),start=(/ri1,rj1,1/),count=(/n1,n2,n3/)) )
        endif
      else
        if( hast )then
          call ncchk( nf90_get_var(ncid,vid,a(1:n1,1:n2,1),start=(/ri1,rj1,it/),count=(/n1,n2,1/)) )
        else
          call ncchk( nf90_get_var(ncid,vid,a(1:n1,1:n2,1),start=(/ri1,rj1/),count=(/n1,n2/)) )
        endif
      endif
      end subroutine wget
#endif

!-----------------------------------------------------------------------
!  ext_mavail = 2:  moisture availability from the external model's own
!  surface fluxes (first time), so that CM1's surface layer, whose fluxes
!  are  SH ~ cp Ch U (thsk - tha)  and  LH ~ Lv Cq U mavail (qsat(tsk) - qa),
!  starts with the same Bowen ratio (Ch = Cq assumed, 2 m values for "a"):
!
!      mavail = (cp/Lv) (LH/SH) (thsk - th2) / (qsat(tsk,psfc) - q2)
!
!  Used on land where the fluxes are clearly upward (daytime):  SH > 25
!  W/m2, LH > 0, thsk - th2 > 0.5 K, qsat - q2 > 0.5 g/kg.  Elsewhere the
!  external field (ext_mavail = 1) is kept.
!-----------------------------------------------------------------------

      subroutine flux_mavail()
      integer :: i,j,nland,nok
      real :: p2,dth,qs,es,dq,m,sumd,sumo
      real, parameter :: xlv = 2.5e6
      real, dimension(:), allocatable :: v
      if( .not. all(hasflx) )then
        print *,'  ext_mavail = 2:  surface fluxes / 2 m fields not in the data (',hasflx,');  using ext_mavail = 1'
        return
      endif
      allocate( v(rnx*rny) )
      nland = 0
      nok = 0
      sumd = 0.0
      sumo = 0.0
      do j=1,rny
      do i=1,rnx
        if( sland(i,j).gt.1.5 ) cycle
        nland = nland+1
        ! 2 m pressure (hydrostatic), and theta difference at surface pressure
        p2 = spsf(i,j)*exp(-2.0*g/(rd*st2(i,j)))
        dth = stsk(i,j) - st2(i,j)*(spsf(i,j)/p2)**(rd/cp)
        es = 611.2*exp(17.67*(stsk(i,j)-273.15)/(stsk(i,j)-29.65))
        qs = eps*es/max(spsf(i,j)-es,1.0)
        dq = qs - sq2(i,j)
        if( sshf(i,j).gt.25.0 .and. slhf(i,j).gt.0.0 .and. dth.gt.0.5 .and. dq.gt.5.0e-4 )then
          m = max(0.0,min(1.0,(cp/xlv)*(slhf(i,j)/sshf(i,j))*dth/dq))
          nok = nok+1
          v(nok) = m
          sumd = sumd+m
          if( hasmav ) sumo = sumo+smav(i,j)
          smav(i,j) = m
        endif
      enddo
      enddo
      if( nok.gt.0 .and. .not. hasmav )then
        ! no external field to fall back on:  mean of the derived values
        m = sumd/nok
        do j=1,rny
        do i=1,rnx
          if( sland(i,j).lt.1.5 .and. .not. (sshf(i,j).gt.25.0) ) smav(i,j) = m
        enddo
        enddo
        hasmav = .true.
      endif
      print *
      print *,'  ext_mavail = 2:  moisture availability from surface fluxes at ',nok,' of ',nland,' land points'
      if( nok.gt.0 )then
        call sortr(v,nok)
        print *,'     derived:  mean ',sumd/nok,'  10/50/90%:',v(max(1,nint(0.1*nok))),v(max(1,nint(0.5*nok))),v(max(1,nint(0.9*nok)))
        if( hasmav ) print *,'     external field at those points (replaced):  mean ',sumo/nok
      endif
      deallocate( v )

      contains

        subroutine sortr(x,n)
        ! insertion sort (once, small n)
        integer, intent(in) :: n
        real, intent(inout) :: x(n)
        integer :: a,b
        real :: t
        do a=2,n
          t = x(a)
          b = a-1
          do while( b.ge.1 )
            if( x(b).le.t ) exit
            x(b+1) = x(b)
            b = b-1
          enddo
          x(b+1) = t
        enddo
        end subroutine sortr

      end subroutine flux_mavail

!-----------------------------------------------------------------------

      subroutine sortsoil()
      integer :: a,b
      real :: t
      real, dimension(rnx,rny) :: f
      do a=1,nsoil-1
      do b=a+1,nsoil
        if( sdep(b).lt.sdep(a) )then
          t = sdep(a)
          sdep(a) = sdep(b)
          sdep(b) = t
          f = stsl(:,:,a)
          stsl(:,:,a) = stsl(:,:,b)
          stsl(:,:,b) = f
        endif
      enddo
      enddo
      end subroutine sortsoil

!-----------------------------------------------------------------------
!  Native columns -> CM1 levels (flattened), on the window
!-----------------------------------------------------------------------

      subroutine process(zhc,zfc,first)

      real, intent(in), dimension(nk) :: zhc
      real, intent(in), dimension(nk+1) :: zfc
      logical, intent(in) :: first

      integer :: i,j,k,l,h,kf,n
      real :: zt,a,dhdx,dhdy,thv1,thv2,zmax,ztop_ext
      real, dimension(nlmax) :: zcol,lnp
      real, dimension(nk) :: thv
      real(8) :: sum

      if( first )then
        zcol_h = zhc
        zcol_f = zfc
        ! mean terrain over the CM1 domain
        sum = 0.0d0
        n = 0
        do j=1,rny
        do i=1,rnx
          if( inside(i,j) )then
            sum = sum + hgt(i,j)
            n = n+1
          endif
        enddo
        enddo
        zbar = real(sum/max(1,n))
      endif

      if( ext_zflat.le.0.0 )then
        print *,'  ext_read:  ext_zflat must be > 0 '
        call stopcm1
      endif
      if( ext_terrain.ge.1 )then
        call process_terrain(zhc,zfc)
        call diag_numbers()
        return
      endif
      ! first level at or above ext_zflat
      kf = nk
      do k=nk,1,-1
        if( zhc(k).ge.ext_zflat ) kf = k
      enddo

      ztop_ext = 1.0e30
      zmax = 0.0
      do j=1,rny
      do i=1,rnx
        do l=1,nl
          zcol(l) = zn(i,j,l)
          lnp(l) = log(pn_(i,j,l))
        enddo
        ztop_ext = min(ztop_ext,zcol(nl))
        zmax = max(zmax,zmap(maxz,hgt(i,j)))
        do k=1,nk
          zt = zmap(zhc(k),hgt(i,j))
          thc(i,j,k) = colint(zcol,tn(i,j,:),zt)
          qvc(i,j,k) = colint(zcol,qvn(i,j,:),zt)
          uc(i,j,k) = colint(zcol,un(i,j,:),zt)
          vc(i,j,k) = colint(zcol,vn(i,j,:),zt)
          pic(i,j,k) = (exp(colint(zcol,lnp,zt))/p00)**(rd/cp)
          do h=1,nh
            if( hhas(h) )then
              qhc(i,j,k,h) = max(0.0,colint(zcol,qhn(i,j,:,h),zt))
            else
              qhc(i,j,k,h) = 0.0
            endif
          enddo
        enddo
        ! pressure below ext_zflat:  hydrostatic from level kf down
        do k=1,nk
          thv(k) = thc(i,j,k)*(1.0+reps*qvc(i,j,k))/(1.0+qvc(i,j,k))
        enddo
        do k=kf-1,1,-1
          pic(i,j,k) = pic(i,j,k+1) + g*(zhc(k+1)-zhc(k))/(cp*0.5*(thv(k)+thv(k+1)))
        enddo
        do k=1,nk+1
          zt = zmap(zfc(k),hgt(i,j))
          wc(i,j,k) = colint(zcol,wn(i,j,:),zt)
        enddo
      enddo
      enddo

      if( zmax.gt.ztop_ext )then
        print *,'  ext_read:  the CM1 top (',maxz,' m, ',zmax,' m MSL) is above the external model top (',ztop_ext,' m MSL)'
        call stopcm1
      endif

      ! w relative to the surfaces Z = const
      do j=1,rny
      do i=1,rnx
        dhdx = ( hgt(min(rnx,i+1),j)-hgt(max(1,i-1),j) )/( real(min(rnx,i+1)-max(1,i-1))*real(pdx) )
        dhdy = ( hgt(i,min(rny,j+1))-hgt(i,max(1,j-1)) )/( real(min(rny,j+1)-max(1,j-1))*real(pdy) )
        do k=2,nk
          a = max(0.0,1.0-zfc(k)/ext_zflat)
          wc(i,j,k) = wc(i,j,k) - a*( dhdx*0.5*(uc(i,j,k-1)+uc(i,j,k)) + dhdy*0.5*(vc(i,j,k-1)+vc(i,j,k)) )
        enddo
        wc(i,j,1) = 0.0
        wc(i,j,nk+1) = 0.0
      enddo
      enddo

      ! numbers that the source does not have:  diagnose from Thompson's
      ! assumed size distributions (snow, graupel)
      call diag_numbers()

      end subroutine process

!-----------------------------------------------------------------------
!  ext_terrain = 1:  the external columns at CM1's terrain-following
!  levels (zhc, zfc:  sigma levels).  The CM1 level k of a column with
!  ground at h (MSL) is at  Z = h + zhc(k)*(ztop - (h-zdat))/ztop  (MSL).
!  Pressure:  external at the model top, hydrostatic below.  w is
!  the external (physical) w;  its value at the ground is CM1's (bcwsfc).
!-----------------------------------------------------------------------

      subroutine process_terrain(zhc,zfc)

      real, intent(in), dimension(nk) :: zhc
      real, intent(in), dimension(nk+1) :: zfc

      integer :: i,j,k,l,h
      real :: zt,hh,ztop_ext
      real, dimension(nlmax) :: zcol,lnp
      real, dimension(nk) :: thv,zk

      ztop_ext = 1.0e30
      do j=1,rny
      do i=1,rnx
        do l=1,nl
          zcol(l) = zn(i,j,l)
          lnp(l) = log(pn_(i,j,l))
        enddo
        ztop_ext = min(ztop_ext,zcol(nl))
        hh = hgt(i,j)-zdat
        do k=1,nk
          zk(k) = hgt(i,j) + zhc(k)*(maxz-hh)/maxz
          zt = zk(k)
          ! theta, qv, ln p:  linear below the lowest external level (a
          ! CM1 level nearer the ground than the external one;  held
          ! constant, theta would be too warm there in stable air, and
          ! the hydrostatic pressure below ext_zflat would vary with the
          ! column depth)
          thc(i,j,k) = colext(zcol,tn(i,j,:),zt)
          qvc(i,j,k) = max(0.0,colext(zcol,qvn(i,j,:),zt))
          uc(i,j,k) = colint(zcol,un(i,j,:),zt)
          vc(i,j,k) = colint(zcol,vn(i,j,:),zt)
          pic(i,j,k) = (exp(colext(zcol,lnp,zt))/p00)**(rd/cp)
          do h=1,nh
            if( hhas(h) )then
              qhc(i,j,k,h) = max(0.0,colint(zcol,qhn(i,j,:,h),zt))
            else
              qhc(i,j,k,h) = 0.0
            endif
          enddo
        enddo
        do k=1,nk
          thv(k) = thc(i,j,k)*(1.0+reps*qvc(i,j,k))/(1.0+qvc(i,j,k))
        enddo
        ! pressure:  external at the model top (the same height, zdat+maxz,
        ! in every column) and hydrostatic below, on CM1's levels.  (From
        ! a sigma level, at a different height in each column, the error
        ! of interpolating ln p would differ between the columns:  a
        ! horizontal pressure gradient that the flow does not have.)
        zt = zdat+maxz
        pic(i,j,nk) = (exp(colint(zcol,lnp,zt))/p00)**(rd/cp) + g*(zt-zk(nk))/(cp*thv(nk))
        do k=nk-1,1,-1
          pic(i,j,k) = pic(i,j,k+1) + g*(zk(k+1)-zk(k))/(cp*0.5*(thv(k)+thv(k+1)))
        enddo
        do k=2,nk
          zt = hgt(i,j) + zfc(k)*(maxz-hh)/maxz
          wc(i,j,k) = colint(zcol,wn(i,j,:),zt)
        enddo
        wc(i,j,1) = 0.0
        wc(i,j,nk+1) = 0.0
      enddo
      enddo

      if( zdat+maxz.gt.ztop_ext )then
        print *,'  ext_read:  the CM1 top (',maxz,' m, ',zdat+maxz,' m MSL) is above the external model top (',ztop_ext,' m MSL)'
        call stopcm1
      endif

      end subroutine process_terrain

      real function zmap(z,h)
      real, intent(in) :: z,h
      zmap = z + zbar + (h-zbar)*max(0.0,1.0-z/ext_zflat)
      end function zmap

      logical function inside(i,j)
      integer, intent(in) :: i,j
      inside = ( wxh(i).ge.minx .and. wxh(i).le.maxx .and. wyh(j).ge.miny .and. wyh(j).le.maxy )
      end function inside

      real function colint(z,f,zt)
      ! linear in z, end values outside
      real, intent(in), dimension(:) :: z,f
      real, intent(in) :: zt
      integer :: l
      if( zt.le.z(1) )then
        colint = f(1)
      elseif( zt.ge.z(nl) )then
        colint = f(nl)
      else
        l = 1
        do while( z(l+1).lt.zt )
          l = l+1
        enddo
        colint = f(l) + (f(l+1)-f(l))*(zt-z(l))/(z(l+1)-z(l))
      endif
      end function colint

      real function colext(z,f,zt)
      ! as colint, but linear (from the lowest two levels) below z(1)
      real, intent(in), dimension(:) :: z,f
      real, intent(in) :: zt
      if( zt.lt.z(1) .and. nl.ge.2 )then
        colext = f(1) + (f(2)-f(1))*(zt-z(1))/(z(2)-z(1))
      else
        colext = colint(z,f,zt)
      endif
      end function colext

!-----------------------------------------------------------------------
!  Snow and graupel numbers from Thompson's size distributions
!  (module_mp_thompson:  Field et al. 2005 snow moments; graupel N0 from
!  the graupel mass content), when the target scheme predicts them and
!  the source does not.
!-----------------------------------------------------------------------

      subroutine diag_numbers()
      real, dimension(10), parameter :: &
        sa = (/ 5.065339, -0.062659, -3.032362, 0.029469, -0.000285, &
                0.31255,   0.000204,  0.003199, 0.0,      -0.015952/), &
        sb = (/ 0.476221, -0.015896,  0.165977, 0.007468, -0.000141, &
                0.060366,  0.000079,  0.000594, 0.0,      -0.003577/)
      real, parameter :: am_s = 0.069, rho_g = 500.0
      integer :: i,j,k
      real :: rho,tk,tc0,loga,bb,smo2,rg,zans,n0,lam,am_g
      logical :: dos,dog

      dos = ( .not. hhas(h_ns) ) .and. hhas(h_qs)
      dog = ( .not. hhas(h_ng) ) .and. hhas(h_qg)
      if( .not.(dos .or. dog) ) return
      am_g = pi*rho_g/6.0
      do k=1,nk
      do j=1,rny
      do i=1,rnx
        tk = thc(i,j,k)*pic(i,j,k)
        rho = p00*pic(i,j,k)**(cp/rd)/( rd*tk*(1.0+reps*qvc(i,j,k))/(1.0+qvc(i,j,k)) )
        if( dos )then
          qhc(i,j,k,h_ns) = 0.0
          if( qhc(i,j,k,h_qs).gt.1.0e-12 )then
            tc0 = min(-0.1,tk-to)
            smo2 = rho*qhc(i,j,k,h_qs)/am_s
            loga = sa(1) + sa(2)*tc0 + sa(5)*tc0*tc0 + sa(9)*tc0*tc0*tc0
            bb   = sb(1) + sb(2)*tc0 + sb(5)*tc0*tc0 + sb(9)*tc0*tc0*tc0
            qhc(i,j,k,h_ns) = 10.0**loga * smo2**bb / rho
          endif
        endif
        if( dog )then
          qhc(i,j,k,h_ng) = 0.0
          if( qhc(i,j,k,h_qg).gt.1.0e-12 )then
            rg = rho*qhc(i,j,k,h_qg)
            zans = 3.0 + 2./7.*(log10(max(1.e-9,rg))+8.)
            zans = max(2.0,min(zans,6.0))
            n0 = 10.0**zans
            lam = (n0*am_g*6.0/rg)**0.25
            qhc(i,j,k,h_ng) = n0/lam/rho
          endif
        endif
      enddo
      enddo
      enddo
      if( dos ) hhas(h_ns) = .true.
      if( dog ) hhas(h_ng) = .true.
      end subroutine diag_numbers

!-----------------------------------------------------------------------
!  Base-state sounding:  domain mean of the first time
!-----------------------------------------------------------------------

      subroutine write_sounding(zhc)
      real, intent(in), dimension(nk) :: zhc
      integer :: i,j,k,n
      real(8), dimension(nk) :: sth,sqv,su,sv,spi
      real :: thv1,pis
      if( ext_terrain.ge.1 )then
        call write_sounding_terrain(zhc)
        return
      endif
      n = 0
      sth = 0.0d0
      sqv = 0.0d0
      su = 0.0d0
      sv = 0.0d0
      spi = 0.0d0
      do j=1,rny
      do i=1,rnx
        if( inside(i,j) )then
          n = n+1
          do k=1,nk
            sth(k) = sth(k) + thc(i,j,k)
            sqv(k) = sqv(k) + qvc(i,j,k)
            su(k) = su(k) + uc(i,j,k)
            sv(k) = sv(k) + vc(i,j,k)
            spi(k) = spi(k) + pic(i,j,k)
          enddo
        endif
      enddo
      enddo
      sth = sth/n
      sqv = sqv/n
      su = su/n
      sv = sv/n
      spi = spi/n
      thv1 = real(sth(1)*(1.0d0+reps*sqv(1))/(1.0d0+sqv(1)))
      pis = real(spi(1)) + g*zhc(1)/(cp*thv1)
      open(unit=41,file=ext_sndfile,status='replace')
      write(41,'(3es18.9)') p00*pis**(cp/rd)/100.0, real(sth(1)), 1000.0*real(sqv(1))
      do k=1,nk
        write(41,'(5es18.9)') zhc(k),real(sth(k)),1000.0*real(sqv(k)),real(su(k)),real(sv(k))
      enddo
      write(41,'(5es18.9)') maxz+1000.0,real(sth(nk)),1000.0*real(sqv(nk)),real(su(nk)),real(sv(nk))
      close(unit=41)
      print *,'  ext_read:  wrote ',ext_sndfile,' (domain mean of the first time, ',n,' columns)'
      end subroutine write_sounding

!-----------------------------------------------------------------------
!  ext_terrain = 1:  domain mean (first time) at the heights zhc above
!  zdat.  Below its ground a column is continued with the theta, qv, u, v
!  of its lowest level above the ground, and pi integrated hydrostatically
!  (as above ext_zflat:  external pressure, below:  hydrostatic), so that
!  every column contributes to every level.

      subroutine write_sounding_terrain(zhc)
      real, intent(in), dimension(nk) :: zhc
      ! Mean of the inside columns at the heights zdat+zhc(k) (m MSL).  Each
      ! level is averaged over the columns where it is above the ground, so
      ! the base state is the environment, not values continued below the
      ! ground;  a level that is below the ground everywhere (only if the
      ! lowest terrain is outside the inside columns) takes the values of
      ! the lowest level above the ground of each column.  The pressure is
      ! the external pressure at and above level kf (first level at or above
      ! ext_zflat) and hydrostatic from the mean profile below.
      integer :: i,j,k,l,kf,kg
      integer, dimension(nk) :: na,nb
      real(8), dimension(nk) :: sth,sqv,su,sv,spi,bth,bqv,bu,bv,bpi
      real :: th,qv,u,v,pp,zt
      real, dimension(nk) :: mth,mqv,mu,mv,mpi,thv
      real, dimension(nlmax) :: zcol,lnp
      real :: thv1,pis,z1,th1,dthdz
      kf = nk
      do k=nk,1,-1
        if( zhc(k).ge.ext_zflat ) kf = k
      enddo
      na = 0
      nb = 0
      sth = 0.0d0
      sqv = 0.0d0
      su = 0.0d0
      sv = 0.0d0
      spi = 0.0d0
      bth = 0.0d0
      bqv = 0.0d0
      bu = 0.0d0
      bv = 0.0d0
      bpi = 0.0d0
      do j=1,rny
      do i=1,rnx
        if( .not. inside(i,j) ) cycle
        do l=1,nl
          zcol(l) = zn(i,j,l)
          lnp(l) = log(pn_(i,j,l))
        enddo
        ! lowest level above the ground
        kg = nk
        do k=nk,1,-1
          if( zdat+zhc(k).ge.hgt(i,j) ) kg = k
        enddo
        ! ext_terrain = 2 (a DEM deeper than the external terrain):  below
        ! the column's lowest CM1 level, theta continues with the column's
        ! gradient over its lowest 1 km, as the external data in CM1's
        ! columns (nest.F, dem_remap), so the base state is that of the
        ! remapped fields
        if( ext_terrain.eq.2 )then
          z1 = hgt(i,j) + zhc(1)*(maxz-(hgt(i,j)-zdat))/maxz
          th1 = colext(zcol,tn(i,j,:),z1)
          dthdz = max( 0.0 , min( 0.01 , (colext(zcol,tn(i,j,:),z1+1000.0)-th1)/1000.0 ) )
        endif
        do k=1,nk
          zt = zdat+zhc(max(k,kg))
          if( ext_terrain.eq.2 .and. zdat+zhc(k).lt.z1 ) zt = z1
          th = colext(zcol,tn(i,j,:),zt)
          if( ext_terrain.eq.2 .and. zdat+zhc(k).lt.z1 ) th = th1 - (z1-(zdat+zhc(k)))*dthdz
          qv = max(0.0,colext(zcol,qvn(i,j,:),zt))
          u = colint(zcol,un(i,j,:),zt)
          v = colint(zcol,vn(i,j,:),zt)
          pp = (exp(colint(zcol,lnp,zt))/p00)**(rd/cp)
          if( k.ge.kg )then
            na(k) = na(k)+1
            sth(k) = sth(k) + th
            sqv(k) = sqv(k) + qv
            su(k) = su(k) + u
            sv(k) = sv(k) + v
            spi(k) = spi(k) + pp
          else
            nb(k) = nb(k)+1
            bth(k) = bth(k) + th
            bqv(k) = bqv(k) + qv
            bu(k) = bu(k) + u
            bv(k) = bv(k) + v
            bpi(k) = bpi(k) + pp
          endif
        enddo
      enddo
      enddo
      do k=1,nk
        if( na(k).gt.0 )then
          mth(k) = real(sth(k)/na(k))
          mqv(k) = real(sqv(k)/na(k))
          mu(k) = real(su(k)/na(k))
          mv(k) = real(sv(k)/na(k))
          mpi(k) = real(spi(k)/na(k))
        else
          mth(k) = real(bth(k)/nb(k))
          mqv(k) = real(bqv(k)/nb(k))
          mu(k) = real(bu(k)/nb(k))
          mv(k) = real(bv(k)/nb(k))
          mpi(k) = real(bpi(k)/nb(k))
        endif
        thv(k) = mth(k)*(1.0+reps*mqv(k))/(1.0+mqv(k))
      enddo
      do k=kf-1,1,-1
        mpi(k) = mpi(k+1) + g*(zhc(k+1)-zhc(k))/(cp*0.5*(thv(k)+thv(k+1)))
      enddo
      thv1 = thv(1)
      pis = mpi(1) + g*zhc(1)/(cp*thv1)
      open(unit=41,file=ext_sndfile,status='replace')
      write(41,'(3es18.9)') p00*pis**(cp/rd)/100.0, mth(1), 1000.0*mqv(1)
      do k=1,nk
        write(41,'(5es18.9)') zhc(k),mth(k),1000.0*mqv(k),mu(k),mv(k)
      enddo
      write(41,'(5es18.9)') maxz+1000.0,mth(nk),1000.0*mqv(nk),mu(nk),mv(nk)
      close(unit=41)
      print *,'  ext_read:  wrote ',ext_sndfile,' (mean of the first time over the columns above the ground,',  &
              ' heights above ',zdat,' m MSL, ',na(1),' of ',na(nk),' columns at the lowest level)'
      end subroutine write_sounding_terrain

!-----------------------------------------------------------------------
!  cm1ext.nc  (same format as cm1nest.nc, see README.nest)
!-----------------------------------------------------------------------

#ifdef NETCDF
      subroutine fcreate(th0c,pi0c,qname,nsl)
      real, intent(in), dimension(nk) :: th0c,pi0c
      character(len=3), intent(in), dimension(maxq) :: qname
      integer, intent(in) :: nsl
      integer :: ncid,dt_,dxs,dxu,dys,dyv,dzs,dzw,n,i,j,vid,dsl
      real, dimension(rnx-1) :: xf
      real, dimension(rny-1) :: yf

      call ncchk( nf90_create(extfile,ior(nf90_clobber,nf90_64bit_offset),ncid) )
      call ncchk( nf90_def_dim(ncid,'time',nf90_unlimited,dt_) )
      call ncchk( nf90_def_dim(ncid,'nxs',rnx-2,dxs) )
      call ncchk( nf90_def_dim(ncid,'nxu',rnx-1,dxu) )
      call ncchk( nf90_def_dim(ncid,'nys',rny-2,dys) )
      call ncchk( nf90_def_dim(ncid,'nyv',rny-1,dyv) )
      call ncchk( nf90_def_dim(ncid,'nzs',nk,dzs) )
      call ncchk( nf90_def_dim(ncid,'nzw',nk+1,dzw) )
      call defv(ncid,'time',nf90_double,(/dt_/),'time since the first external time','s')
      call defv(ncid,'xh',nf90_float,(/dxs/),'x of scalar points','m')
      call defv(ncid,'xf',nf90_float,(/dxu/),'x of u points','m')
      call defv(ncid,'yh',nf90_float,(/dys/),'y of scalar points','m')
      call defv(ncid,'yf',nf90_float,(/dyv/),'y of v points','m')
      call defv(ncid,'zh',nf90_float,(/dzs/),'height of scalar points','m')
      call defv(ncid,'zf',nf90_float,(/dzw/),'height of w points','m')
      call defv(ncid,'th0',nf90_float,(/dzs/),'base-state potential temperature','K')
      call defv(ncid,'pi0',nf90_float,(/dzs/),'base-state nondimensional pressure','')
      call defv(ncid,'u',nf90_float,(/dxu,dys,dzs,dt_/),'x velocity (ground relative)','m/s')
      call defv(ncid,'v',nf90_float,(/dxs,dyv,dzs,dt_/),'y velocity (ground relative)','m/s')
      call defv(ncid,'w',nf90_float,(/dxs,dys,dzw,dt_/),'vertical velocity','m/s')
      call defv(ncid,'th',nf90_float,(/dxs,dys,dzs,dt_/),'potential temperature perturbation','K')
      call defv(ncid,'pi',nf90_float,(/dxs,dys,dzs,dt_/),'nondimensional pressure perturbation','')
      if( imoist.eq.1 )then
        do n=1,numq
          if( qavail(qname(n)) ) call defv(ncid,'q_'//trim(qname(n)),nf90_float,(/dxs,dys,dzs,dt_/),'moisture variable '//trim(qname(n)),'')
        enddo
      endif
      call defv(ncid,'terrain',nf90_float,(/dxs,dys/),'external terrain height (flattened)','m')
      if( sfchas )then
        ! surface (fixed to the ground):  for the cells that a moving
        ! domain uncovers (nest.F).  Soil temperature, moisture availability
        ! and roughness apply to land only (sfc_landonly = 1).
        call ncchk( nf90_def_dim(ncid,'nsoil',nsl,dsl) )
        call defv(ncid,'sfc_tsk',nf90_float,(/dxs,dys,dt_/),'skin temperature','K')
        call defv(ncid,'sfc_xland',nf90_float,(/dxs,dys,dt_/),'land (1) or water (2)','')
        call defv(ncid,'sfc_lu',nf90_float,(/dxs,dys,dt_/),'USGS land use category','')
        call defv(ncid,'sfc_tmn',nf90_float,(/dxs,dys,dt_/),'deep soil temperature','K')
        if( knsoil.gt.0 )then
          call defv(ncid,'sfc_tslb',nf90_float,(/dxs,dys,dsl,dt_/),'soil temperature at the CM1 slab levels','K')
        endif
        if( hasmav ) call defv(ncid,'sfc_mavail',nf90_float,(/dxs,dys,dt_/),'moisture availability','')
        if( haszn ) call defv(ncid,'sfc_znt',nf90_float,(/dxs,dys,dt_/),'roughness length','m')
        call ncchk( nf90_put_att(ncid,nf90_global,'sfc_landonly',1) )
      endif
      call ncchk( nf90_put_att(ncid,nf90_global,'cm1_nest_version',1) )
      call ncchk( nf90_put_att(ncid,nf90_global,'source',trim(ext_type)) )
      ! the data are fixed to the ground (winds relative to the ground);
      ! the CM1 domain moves over them as a moving nest when umove,vmove
      ! are not zero (nest.F)
      call ncchk( nf90_put_att(ncid,nf90_global,'umove',0.0) )
      call ncchk( nf90_put_att(ncid,nf90_global,'vmove',0.0) )
      call ncchk( nf90_put_att(ncid,nf90_global,'automove',0) )
      call ncchk( nf90_put_att(ncid,nf90_global,'ztop',maxz) )
      call ncchk( nf90_put_att(ncid,nf90_global,'ptype',ptype) )
      call ncchk( nf90_put_att(ncid,nf90_global,'ctrlat',ctrlat) )
      call ncchk( nf90_put_att(ncid,nf90_global,'ctrlon',ctrlon) )
      call ncchk( nf90_put_att(ncid,nf90_global,'zbar',zbar) )
      call ncchk( nf90_put_att(ncid,nf90_global,'ext_zflat',ext_zflat) )
      ! ext_terrain = 1:  zh, zf are sigma levels, and th, pi are full
      ! fields (th0 = pi0 = 0 here);  z = 0 at zdatum (m MSL)
      call ncchk( nf90_put_att(ncid,nf90_global,'ext_terrain',min(1,ext_terrain)) )
      call ncchk( nf90_put_att(ncid,nf90_global,'zdatum',zdat) )
      call ncchk( nf90_put_att(ncid,nf90_global,'i1_external',ri1+1) )
      call ncchk( nf90_put_att(ncid,nf90_global,'j1_external',rj1+1) )
      call ncchk( nf90_enddef(ncid) )
      do i=1,rnx-1
        xf(i) = 0.5*(wxh(i)+wxh(i+1))
      enddo
      do j=1,rny-1
        yf(j) = 0.5*(wyh(j)+wyh(j+1))
      enddo
      call putv(ncid,'xh',wxh(2:rnx-1))
      call putv(ncid,'xf',xf)
      call putv(ncid,'yh',wyh(2:rny-1))
      call putv(ncid,'yf',yf)
      call putv(ncid,'zh',zcol_h)
      call putv(ncid,'zf',zcol_f)
      call putv(ncid,'th0',th0c)
      call putv(ncid,'pi0',pi0c)
      call ncchk( nf90_inq_varid(ncid,'terrain',vid) )
      call ncchk( nf90_put_var(ncid,vid,hgt(2:rnx-1,2:rny-1)) )
      call ncchk( nf90_close(ncid) )
      end subroutine fcreate

      subroutine frecord(r,th0c,pi0c,qname,nsl)
      integer, intent(in) :: r
      real, intent(in), dimension(nk) :: th0c,pi0c
      character(len=3), intent(in), dimension(maxq) :: qname
      integer, intent(in) :: nsl
      integer :: ncid,vid,i,j,k,n,h,hh,l,c
      real, allocatable, dimension(:,:,:) :: a
      real, dimension(nsl) :: zsl
      real :: zbot

      call ncchk( nf90_open(extfile,nf90_write,ncid) )
      call ncchk( nf90_inq_varid(ncid,'time',vid) )
      call ncchk( nf90_put_var(ncid,vid,(/tsec(r)-tsec(1)/),start=(/r/),count=(/1/)) )

      allocate( a(rnx-1,rny-2,nk) )
      do k=1,nk
      do j=2,rny-1
      do i=1,rnx-1
        a(i,j-1,k) = 0.5*(uc(i,j,k)+uc(i+1,j,k))
      enddo
      enddo
      enddo
      call put4(ncid,'u',a,r)
      deallocate( a )

      allocate( a(rnx-2,rny-1,nk) )
      do k=1,nk
      do j=1,rny-1
      do i=2,rnx-1
        a(i-1,j,k) = 0.5*(vc(i,j,k)+vc(i,j+1,k))
      enddo
      enddo
      enddo
      call put4(ncid,'v',a,r)
      deallocate( a )

      call put4(ncid,'w',wc(2:rnx-1,2:rny-1,:),r)

      allocate( a(rnx-2,rny-2,nk) )
      do k=1,nk
        a(:,:,k) = thc(2:rnx-1,2:rny-1,k) - th0c(k)
      enddo
      call put4(ncid,'th',a,r)
      do k=1,nk
        a(:,:,k) = pic(2:rnx-1,2:rny-1,k) - pi0c(k)
      enddo
      call put4(ncid,'pi',a,r)
      if( imoist.eq.1 )then
        do n=1,numq
          if( trim(qname(n)).eq.'qv' )then
            call put4(ncid,'q_qv',qvc(2:rnx-1,2:rny-1,:),r)
          else
            h = hslot(qname(n))
            if( h.gt.0 )then
            if( hhas(h) )then
              hh = 0
              if( h.eq.h_qg ) hh = h_qh
              if( h.eq.h_ng ) hh = h_nh
              if( h.eq.h_vg ) hh = h_vh
              if( hh.gt.0 )then
                if( .not.( hhas(hh) .and. .not. hailq(qname) ) ) hh = 0
              endif
              if( hh.gt.0 )then
                ! hail in the external data, none in CM1's scheme:  hail
                ! mass, number and volume go to graupel
                call put4(ncid,'q_'//trim(qname(n)),qhc(2:rnx-1,2:rny-1,:,h)+qhc(2:rnx-1,2:rny-1,:,hh),r)
              else
                call put4(ncid,'q_'//trim(qname(n)),qhc(2:rnx-1,2:rny-1,:,h),r)
              endif
            endif
            endif
          endif
        enddo
      endif
      deallocate( a )

      if( sfchas )then
        ! CM1 slab levels (as in init_surface)
        zsl(1) = 0.005
        do l=2,nsl
          zsl(l) = zsl(l-1) + 0.005*(2.0**(l-2)) + 0.005*(2.0**(l-1))
        enddo
        zbot = 0.01*(2.0**nsl-1.0)
        allocate( a(rnx-2,rny-2,max(nsl,1)) )
        a(:,:,1) = stsk(2:rnx-1,2:rny-1)
        call put3(ncid,'sfc_tsk',a(:,:,1),r)
        a(:,:,1) = kland(2:rnx-1,2:rny-1)
        call put3(ncid,'sfc_xland',a(:,:,1),r)
        do j=2,rny-1
        do i=2,rnx-1
          ! as ext_sfc_land
          if( kland(i,j).gt.1.5 )then
            c = 16
          elseif( hasvg )then
            c = nint(kvg(i,j))
            if( trim(lutype).eq.'IGBP' ) c = igbp2usgs(c)
            if( c.eq.16 .or. c.le.0 ) c = lu0
          else
            c = lu0
          endif
          a(i-1,j-1,1) = real(c)
        enddo
        enddo
        call put3(ncid,'sfc_lu',a(:,:,1),r)
        do j=2,rny-1
        do i=2,rnx-1
          if( knsoil.gt.0 )then
            a(i-1,j-1,1) = soilp(i,j,zbot)
          else
            a(i-1,j-1,1) = stsk(i,j)
          endif
        enddo
        enddo
        call put3(ncid,'sfc_tmn',a(:,:,1),r)
        if( knsoil.gt.0 )then
          do l=1,nsl
          do j=2,rny-1
          do i=2,rnx-1
            a(i-1,j-1,l) = soilp(i,j,zsl(l))
          enddo
          enddo
          enddo
          call put4(ncid,'sfc_tslb',a(:,:,1:nsl),r)
        endif
        if( hasmav )then
          a(:,:,1) = kmav(2:rnx-1,2:rny-1)
          call put3(ncid,'sfc_mavail',a(:,:,1),r)
        endif
        if( haszn )then
          a(:,:,1) = kznt(2:rnx-1,2:rny-1)
          call put3(ncid,'sfc_znt',a(:,:,1),r)
        endif
        deallocate( a )
      endif

      call ncchk( nf90_close(ncid) )
      end subroutine frecord

      subroutine put3(ncid,name,a,r)
      integer, intent(in) :: ncid,r
      character(len=*), intent(in) :: name
      real, intent(in), dimension(:,:) :: a
      integer :: vid
      call ncchk( nf90_inq_varid(ncid,name,vid) )
      call ncchk( nf90_put_var(ncid,vid,a,start=(/1,1,r/),count=(/size(a,1),size(a,2),1/)) )
      end subroutine put3

      real function soilp(i,j,z)
      ! held soil temperature at window point (i,j), depth z (as soilt)
      integer, intent(in) :: i,j
      real, intent(in) :: z
      integer :: l
      if( z.le.kdep(1) )then
        soilp = ktsl(i,j,1)
      elseif( z.ge.kdep(knsoil) )then
        soilp = ktsl(i,j,knsoil)
      else
        l = 1
        do while( kdep(l+1).lt.z )
          l = l+1
        enddo
        soilp = ktsl(i,j,l) + (ktsl(i,j,l+1)-ktsl(i,j,l))*(z-kdep(l))/(kdep(l+1)-kdep(l))
      endif
      end function soilp

      subroutine put4(ncid,name,a,r)
      integer, intent(in) :: ncid,r
      character(len=*), intent(in) :: name
      real, intent(in), dimension(:,:,:) :: a
      integer :: vid
      call ncchk( nf90_inq_varid(ncid,name,vid) )
      call ncchk( nf90_put_var(ncid,vid,a,start=(/1,1,1,r/),count=(/size(a,1),size(a,2),size(a,3),1/)) )
      end subroutine put4

      subroutine defv(ncid,name,xtype,dims,lname,units)
      integer, intent(in) :: ncid,xtype
      integer, intent(in), dimension(:) :: dims
      character(len=*), intent(in) :: name,lname,units
      integer :: vid
      call ncchk( nf90_def_var(ncid,name,xtype,dims,vid) )
      call ncchk( nf90_put_att(ncid,vid,'long_name',lname) )
      call ncchk( nf90_put_att(ncid,vid,'units',units) )
      end subroutine defv

      subroutine putv(ncid,name,a)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      real, intent(in), dimension(:) :: a
      integer :: vid
      call ncchk( nf90_inq_varid(ncid,name,vid) )
      call ncchk( nf90_put_var(ncid,vid,a) )
      end subroutine putv

      subroutine ncchk(status)
      integer, intent(in) :: status
      if( status.ne.nf90_noerr )then
        print *,'  ext_read netCDF error: ',trim(nf90_strerror(status))
        call stopcm1
      endif
      end subroutine ncchk
#endif

      logical function qavail(name)
      ! is this CM1 moisture variable in the external data?
      character(len=3), intent(in) :: name
      integer :: h
      qavail = ( trim(name).eq.'qv' )
      h = hslot(name)
      if( h.gt.0 )then
        if( hhas(h) ) qavail = .true.
      endif
      end function qavail

      integer function hslot(name)
      ! the external-data slot of a CM1 moisture variable (0:  none);
      ! numbers:  Morrison/Thompson/P3 names (nc*) and NSSL names (c**)
      character(len=3), intent(in) :: name
      select case( trim(name) )
        case( 'qc' )
          hslot = h_qc
        case( 'qr' )
          hslot = h_qr
        case( 'qi' )
          hslot = h_qi
        case( 'qs' )
          hslot = h_qs
        case( 'qg' )
          hslot = h_qg
        case( 'nci','cci' )
          hslot = h_ni
        case( 'ncr','crw' )
          hslot = h_nr
        case( 'ncc','ccw' )
          hslot = h_nc
        case( 'ncs','csw' )
          hslot = h_ns
        case( 'ncg','chw' )
          hslot = h_ng
        case( 'qhl' )
          hslot = h_qh
        case( 'chl' )
          hslot = h_nh
        case( 'vhw' )
          hslot = h_vg
        case( 'vhl' )
          hslot = h_vh
        case default
          hslot = 0
      end select
      end function hslot

      logical function hailq(qname)
      ! does CM1's scheme have hail?
      character(len=3), intent(in), dimension(maxq) :: qname
      integer :: n
      hailq = .false.
      do n=1,numq
        if( trim(qname(n)).eq.'qhl' ) hailq = .true.
      enddo
      end function hailq

!-----------------------------------------------------------------------
!  Surface:  share the window surface fields with every processor
!-----------------------------------------------------------------------

      subroutine bcast_sfc()
#ifdef MPI
      integer :: ierr
      call MPI_BCAST(rnx,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(rny,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(sfchas,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      if( myid.ne.0 )then
        allocate( wxh(rnx), wyh(rny) )
        allocate( stsk(rnx,rny), sland(rnx,rny), svg(rnx,rny), sznt(rnx,rny), smav(rnx,rny) )
        allocate( stsl(rnx,rny,nsoilmax) )
      endif
      call MPI_BCAST(wxh,rnx,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(wyh,rny,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pdx,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pdy,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(hasvg ,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(haszn ,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(hasmav,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(hastsl,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(nsoil ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(sdep,nsoilmax,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(lutype,len(lutype),MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(stsk ,rnx*rny,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(sland,rnx*rny,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(svg  ,rnx*rny,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(sznt ,rnx*rny,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(smav ,rnx*rny,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(stsl ,rnx*rny*nsoilmax,MPI_REAL,0,MPI_COMM_WORLD,ierr)
#endif
      end subroutine bcast_sfc

      subroutine sfc_weights(x,y,i,j,wi,wj,inear,jnear)
      ! bilinear weights on the window (mass points), and the nearest point
      real, intent(in) :: x,y
      integer, intent(out) :: i,j,inear,jnear
      real, intent(out) :: wi,wj
      real :: fi,fj
      fi = 1.0 + (x-wxh(1))/real(pdx)
      fj = 1.0 + (y-wyh(1))/real(pdy)
      i = max(1,min(rnx-1,floor(fi)))
      j = max(1,min(rny-1,floor(fj)))
      wi = max(0.0,min(1.0,fi-i))
      wj = max(0.0,min(1.0,fj-j))
      inear = max(1,min(rnx,nint(fi)))
      jnear = max(1,min(rny,nint(fj)))
      end subroutine sfc_weights

      real function bil(f,i,j,wi,wj)
      real, intent(in), dimension(:,:) :: f
      integer, intent(in) :: i,j
      real, intent(in) :: wi,wj
      bil = (1.0-wi)*(1.0-wj)*f(i,j) + wi*(1.0-wj)*f(i+1,j)    &
          + (1.0-wi)*wj*f(i,j+1) + wi*wj*f(i+1,j+1)
      end function bil

!-----------------------------------------------------------------------
!  Called from init_surface (before the soil profile is set):
!  skin temperature, land/water, land use, deep soil temperature
!-----------------------------------------------------------------------

      subroutine ext_sfc_land(xh,yh,tsk,tmn,xland,lu_index,zbot)
      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(jb:je) :: yh
      real, intent(inout), dimension(ib:ie,jb:je) :: tsk,xland
      real, intent(inout), dimension(ibl:iel,jbl:jel) :: tmn
      integer, intent(inout), dimension(ibl:iel,jbl:jel) :: lu_index
      real, intent(in) :: zbot
      integer :: i,j,ii,jj,in,jn,c
      real :: wi,wj
      if( ext_read.ne.1 .or. .not. sfchas ) return
      do j=jb,je
      do i=ib,ie
        call sfc_weights(xh(i),yh(j),ii,jj,wi,wj,in,jn)
        tsk(i,j) = bil(stsk,ii,jj,wi,wj)
        xland(i,j) = sland(in,jn)
        if( xland(i,j).gt.1.5 )then
          lu_index(i,j) = 16
        elseif( hasvg )then
          c = nint(svg(in,jn))
          if( trim(lutype).eq.'IGBP' )then
            lu_index(i,j) = igbp2usgs(c)
          else
            lu_index(i,j) = c
          endif
          if( lu_index(i,j).eq.16 .or. lu_index(i,j).le.0 ) lu_index(i,j) = lu0
        endif
        if( hastsl .and. xland(i,j).lt.1.5 )then
          tmn(i,j) = soilt(ii,jj,wi,wj,zbot)
        else
          tmn(i,j) = tsk(i,j)
        endif
      enddo
      enddo
      end subroutine ext_sfc_land

!-----------------------------------------------------------------------
!  Called from init_surface (after the land-use table):  soil temperature
!  profile, moisture availability, roughness
!-----------------------------------------------------------------------

      subroutine ext_sfc_soil(xh,yh,nsl,zs,tslb,xland,mavail,znt)
      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(jb:je) :: yh
      integer, intent(in) :: nsl
      real, intent(in), dimension(nsl) :: zs
      real, intent(inout), dimension(ibl:iel,jbl:jel,nsl) :: tslb
      real, intent(in), dimension(ib:ie,jb:je) :: xland
      real, intent(inout), dimension(ibl:iel,jbl:jel) :: mavail
      real, intent(inout), dimension(ib:ie,jb:je) :: znt
      integer :: i,j,l,ii,jj,in,jn
      real :: wi,wj
      if( ext_read.ne.1 .or. .not. sfchas ) return
      do j=jb,je
      do i=ib,ie
        if( xland(i,j).gt.1.5 ) cycle
        call sfc_weights(xh(i),yh(j),ii,jj,wi,wj,in,jn)
        if( hastsl )then
          do l=1,nsl
            tslb(i,j,l) = soilt(ii,jj,wi,wj,zs(l))
          enddo
        endif
        if( hasmav ) mavail(i,j) = max(0.0,min(1.0,bil(smav,ii,jj,wi,wj)))
        if( haszn ) znt(i,j) = max(1.0e-5,bil(sznt,ii,jj,wi,wj))
      enddo
      enddo
      end subroutine ext_sfc_soil

      real function soilt(ii,jj,wi,wj,z)
      ! soil temperature at depth z (m), linear between the external levels
      integer, intent(in) :: ii,jj
      real, intent(in) :: wi,wj,z
      integer :: l
      real :: t1,t2
      if( z.le.sdep(1) )then
        soilt = bil(stsl(:,:,1),ii,jj,wi,wj)
      elseif( z.ge.sdep(nsoil) )then
        soilt = bil(stsl(:,:,nsoil),ii,jj,wi,wj)
      else
        l = 1
        do while( sdep(l+1).lt.z )
          l = l+1
        enddo
        t1 = bil(stsl(:,:,l),ii,jj,wi,wj)
        t2 = bil(stsl(:,:,l+1),ii,jj,wi,wj)
        soilt = t1 + (t2-t1)*(z-sdep(l))/(sdep(l+1)-sdep(l))
      endif
      end function soilt

      integer function igbp2usgs(c)
      ! MODIS IGBP (20 categories, as in HRRR/WRF) -> USGS 24 (LANDUSE.TBL)
      integer, intent(in) :: c
      integer, dimension(20), parameter :: tab = (/ 14,13,12,11,15, 8, 8,10,10, 7, &
                                                   17, 2, 1, 5,24,19,16,21,22,23 /)
      if( c.ge.1 .and. c.le.20 )then
        igbp2usgs = tab(c)
      else
        igbp2usgs = 0
      endif
      end function igbp2usgs

!-----------------------------------------------------------------------
!  Dates
!-----------------------------------------------------------------------

      real(8) function date2sec(yy,mo,dd,hh,mi,ss)
      integer, intent(in) :: yy,mo,dd,hh,mi,ss
      integer :: y,m,era,yoe,doy,doe,days
      ! days from civil (H. Hinnant)
      y = yy
      if( mo.le.2 ) y = y-1
      era = y/400
      if( y.lt.0 .and. mod(y,400).ne.0 ) era = era-1
      yoe = y - era*400
      m = mo
      if( m.gt.2 )then
        m = m-3
      else
        m = m+9
      endif
      doy = (153*m+2)/5 + dd-1
      doe = yoe*365 + yoe/4 - yoe/100 + doy
      days = era*146097 + doe - 719468
      date2sec = dble(days)*86400.0d0 + dble(hh*3600+mi*60+ss)
      end function date2sec

      subroutine sec2date(t,yy,mo,dd,hh,mi,ss)
      real(8), intent(in) :: t
      integer, intent(out) :: yy,mo,dd,hh,mi,ss
      integer :: z,era,doe,yoe,doy,mp,s
      z = floor(t/86400.0d0)
      s = nint(t - dble(z)*86400.0d0)
      z = z + 719468
      era = z/146097
      if( z.lt.0 ) era = (z-146096)/146097
      doe = z - era*146097
      yoe = (doe - doe/1460 + doe/36524 - doe/146096)/365
      yy = yoe + era*400
      doy = doe - (365*yoe + yoe/4 - yoe/100)
      mp = (5*doy+2)/153
      dd = doy - (153*mp+2)/5 + 1
      if( mp.lt.10 )then
        mo = mp+3
      else
        mo = mp-9
      endif
      if( mo.le.2 ) yy = yy+1
      hh = s/3600
      mi = mod(s,3600)/60
      ss = mod(s,60)
      end subroutine sec2date

      real(8) function str2sec(s)
      character(len=*), intent(in) :: s     ! YYYY-MM-DD_HH:MM:SS
      integer :: yy,mo,dd,hh,mi,ss
      read(s(1:4),*) yy
      read(s(6:7),*) mo
      read(s(9:10),*) dd
      read(s(12:13),*) hh
      read(s(15:16),*) mi
      read(s(18:19),*) ss
      str2sec = date2sec(yy,mo,dd,hh,mi,ss)
      end function str2sec

  END MODULE ext_module

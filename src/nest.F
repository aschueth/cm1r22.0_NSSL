  MODULE nest_module

  !-----------------------------------------------------------------------
  !  One-way nesting:  a CM1 "parent" run writes its state over a
  !  subregion to the file cm1nest.nc, and a CM1 "nest" run (usually a
  !  finer grid over a smaller domain) starts from, and is driven at its
  !  lateral boundaries by, those fields.  See README.nest.
  !
  !  Parent  (nest_write = 1):
  !    Every nest_wfrq seconds (starting at nest_wstart) writes u, v, w,
  !    theta', pi', every moisture variable, and TKE (if used) on the
  !    parent grid over [nest_wx1,nest_wx2] x [nest_wy1,nest_wy2], plus a
  !    margin of ngxy+2 parent grid points.
  !
  !  Nest  (nest_read = 1, with wbc=ebc=sbc=nbc=2):
  !    - Parent time = nest_t0 + nest model time.  Parent records are
  !      interpolated (trilinear in space, linear in time) to the nest
  !      grid; the nest's southwest corner is at (nest_x0,nest_y0) in
  !      parent coordinates.
  !    - Initial conditions: parent fields at parent time nest_t0.
  !    - Lateral boundaries:
  !        * the normal velocity on the boundary faces (every acoustic
  !          step) and every ghost cell come from the parent; advection
  !          uses the ghost cells (no zero-gradient inflow condition)
  !        * relaxation zone of nest_nrelax grid cells:  Newtonian
  !          relaxation toward the parent with time scale nest_taubdy at
  !          the boundary, weakening linearly to zero across the zone
  !        * nest_sbc = 2:  scalars (theta, moisture, TKE) are not set or
  !          relaxed where the flow leaves the nest (by the parent's normal
  !          velocity at the nearest boundary)
  !    - Optional nudging toward the parent above nest_znudge (ramped
  !      in over nest_dznudge, time scale nest_tautop).
  !
  !  The boundary values depend only on position and time, so they are
  !  identical for any number of processors and on restarts.
  !
  !  Moving nest:  the nest may move relative to the parent (its own
  !  umove,vmove differ from the parent's, or either one is moved by
  !  automove).  Parent data are then interpolated at fixed positions in
  !  the parent's frame (as for a fixed nest), at the nest's current
  !  position:  the nest point x is at parent x = nest_x0 + (x - x(1)) +
  !  Dn(t) - (Dp(t0+t) - Dp(t0)), with Dn the nest's total displacement
  !  (domainlocx, kept in restart files) and Dp the parent's (per record
  !  in the parent file, linear in between).  The position is updated at
  !  the start of each time step and after automove changes umove,vmove,
  !  and the parent winds are made relative to the nest
  !  (u + umove_parent - umove).  Each processor keeps the parent records
  !  over its part of the nest (plus a margin), and reloads them when the
  !  nest has moved past the margin.
  !-----------------------------------------------------------------------

#ifdef MPI
  use mpi
#endif
#ifdef NETCDF
  use netcdf
#endif
  use input
  use constants, only : cp,p00,rd,rv,cpdrd,rddcv,g,eps
  use ext_module, only : ext_dem,ext_zsc,ext_he,ext_tver
  implicit none

  private
  public :: nest_newbase,                                                  &
            nest_write_step, nest_read_init, nest_ic, nest_ic2, nest_need,  &
            nest_fill_all, nest_ghost_u, nest_ghost_v, nest_ghost_w,  &
            nest_ghost_s, nest_bnd_uv, nest_relax, nest_refill,       &
            nest_sfc_ic, nest_sfc_move, dem_sfc_ic, shift2

  integer, parameter, public :: nv_w = 1, nv_tke = 2, nv_th = 3, nv_pi = 4, nv_q = 10

  ! true when the nest moves relative to the parent (set in nest_read_init)
  logical, public :: nest_moving = .false.

  character(len=*), parameter :: nestfile = 'cm1nest.nc'
  ! file read by a nest:  cm1nest.nc, or cm1ext.nc with ext_read = 1 (extdata.F)
  character(len=16) :: nestrfile = 'cm1nest.nc'
  integer, parameter :: nslot = 3
  double precision, parameter :: teps = 1.0d-6

  !----- parent (writer) -----
  logical :: wready = .false.
  integer :: gi1,gi2,gj1,gj2,wnx,wny,wrec
  double precision :: nestwtim

  !----- nest (reader) -----
  logical :: rready = .false.
  integer :: pnx,pny,pnz,pnrec
  double precision :: t0
  real, allocatable, dimension(:) :: pxh,pxf,pyh,pyf,pzh,pzf,pth0,ppi0
  double precision, allocatable, dimension(:) :: ptime
  logical, allocatable, dimension(:) :: qhas
  character(len=3), allocatable, dimension(:) :: qnm
  logical :: tkehas,ppxhas,diahas
  integer, allocatable, dimension(:) :: ixs,ixu,jys,jyv,kzs,kzw
  real,    allocatable, dimension(:) :: wxs,wxu,wys,wyv,wzs,wzw,dth,dpi
  integer :: ixbw(1),ixbe(1),jybs(1),jybn(1)
  ! cm1ext.nc with ext_terrain = 1:  sigma levels and full theta, pi (the
  ! base state of each column, th0n and pi0n, is subtracted)
  logical :: nterr = .false.
  real, allocatable, dimension(:,:,:) :: th0n,pi0n
  ! ext_terrain = 2:  CM1's sigma levels (dem_remap)
  real, allocatable, dimension(:) :: nsig,nsigf
  ! ext_terrain = 2:  air temperature, qv and pressure at the lowest level
  ! of each column of each slot, before (0:  on the external terrain) and
  ! after (1:  on CM1's terrain) dem_remap  (dem_sfc_ic)
  real, allocatable, dimension(:,:,:) :: dsT0,dsT1,dsq0,dsq1,dsp0,dsp1
  real    :: wxbw(1),wxbe(1),wybs(1),wybn(1)
  integer, dimension(nslot) :: srec
  double precision, dimension(nslot) :: stim
  real, allocatable, dimension(:,:,:,:) :: bu,bv,bw,bt,bp,bk
  real, allocatable, dimension(:,:,:,:,:) :: bq
  real, allocatable, dimension(:,:,:) :: bnw,bne,bns,bnn
  real, allocatable, dimension(:,:) :: shs,shu,shv
  real, allocatable, dimension(:) :: shz,shzw

  !----- moving nest (reader) -----
  ! nest coordinates (copies, to recompute the weights)
  real, allocatable, dimension(:) :: cxh,cxf,cyh,cyf
  real :: cxw,cxe,cys,cyn
  double precision :: xorg,yorg
  ! parent motion per record:  umove,vmove and total displacement
  integer :: pauto = 0
  real :: pum = 0.0, pvm = 0.0
  logical :: pmotvar = .false.
  real, allocatable, dimension(:) :: pumr,pvmr
  double precision, allocatable, dimension(:) :: pdlx,pdly
  ! position and nest umove,vmove of the current weights
  logical :: posset = .false.
  double precision :: curx = 0.0d0, cury = 0.0d0
  real :: curum = 0.0, curvm = 0.0
  integer :: curtv = -1
  ! margin (parent grid points) of the stored parent regions
  integer :: pmg = 4
  ! parent records over a region (parent indices of scalar points
  ! i1:i2, j1:j2;  u has i1:i2+1, v has j1:j2+1):  the processor's part
  ! of the nest (all fields), and strips at the four boundary faces
  ! (u on the west/east faces, v on the south/north faces)
  type preg
    integer :: i1 = 1, i2 = 0, j1 = 1, j2 = 0
    real, allocatable, dimension(:,:,:) :: u,v,w,t,p,k
    real, allocatable, dimension(:,:,:,:) :: q
  end type preg
  type(preg), dimension(nslot) :: rgm,rgw,rge,rgs,rgn

  !----- surface fields (moving domains;  README.nest) -----
  ! A domain that moves over the ground (imove = 1) keeps its surface
  ! fields fixed to the ground by whole-cell shifts (sfc_shift):  after
  ! nshx,nshy shifts, the surface fields of cell i are those of the ground
  ! under x(i) + nshx*dx at t=0.  The cells uncovered by a shift get the
  ! parent's (or the external data's) surface there.
  logical :: shinit = .false.
  integer :: nshx = 0, nshy = 0
  ! writer:  number of soil levels
  integer :: wnsl = 0
  ! reader:  surface fields in the parent file
  logical :: psfc = .false.       ! file has surface fields
  logical :: plandonly = .false.  ! (cm1ext.nc) soil, mavail, znt for land only
  logical :: phtsl = .false., phmav = .false., phznt = .false., phtab = .false.
  integer :: pnsl = 0
  ! per record:  the parent's surface fields of cell i are the ground at
  ! parent x(i) + psox(r)
  double precision, allocatable, dimension(:) :: psox,psoy
  type sfcrec
    integer :: r = 0
    real, allocatable, dimension(:,:) :: tsk,tmn,xl,lu,mav,znt,emi,thc,alb
    real, allocatable, dimension(:,:,:) :: tsl
  end type sfcrec
  type(sfcrec), dimension(2) :: sc

  CONTAINS

!-----------------------------------------------------------------------
!  Parent:  write a record every nest_wfrq seconds
!-----------------------------------------------------------------------

      subroutine nest_write_step(mtime,restarted,xhref,xfref,yhref,yfref,zh,zf,th0,pi0,qname, &
                                 ua,va,wa,tha,ppi,qa,tkea,ppx,qpten,qtten,qvten,qcten,  &
                                 domainlocx,domainlocy,                                 &
                                 nsl,tsk,tmn,tslb,xland,lu_index,mavail,znt,emiss,thc,albd)

      double precision, intent(in) :: mtime
      double precision, intent(in) :: domainlocx,domainlocy
      integer, intent(in) :: nsl
      real, intent(in), dimension(ib:ie,jb:je) :: tsk,xland,znt
      real, intent(in), dimension(ibl:iel,jbl:jel) :: tmn,mavail,emiss,thc,albd
      real, intent(in), dimension(ibl:iel,jbl:jel,nsl) :: tslb
      integer, intent(in), dimension(ibl:iel,jbl:jel) :: lu_index
      logical, intent(in) :: restarted
      real, intent(in), dimension(1-ngxy:nx+ngxy+1) :: xhref,xfref
      real, intent(in), dimension(1-ngxy:ny+ngxy+1) :: yhref,yfref
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh,th0,pi0
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
      character(len=3), intent(in), dimension(maxq) :: qname
      real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua
      real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: wa
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: tha,ppi
      real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qa
      real, intent(in), dimension(ibt:iet,jbt:jet,kbt:ket) :: tkea
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: ppx
      real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem) :: qpten,qtten,qvten,qcten

      if( nest_write.ne.1 ) return

      wnsl = 0
      if( sfcmodel.ge.1 ) wnsl = nsl
      if( sfc_shift ) call sfc_shift_init(domainlocx,domainlocy)

      if( .not. wready )then
        call wsetup(mtime,restarted,xhref,xfref,yhref,yfref,zh,zf,th0,pi0,qname)
        wready = .true.
      endif

      if( mtime.lt.(nestwtim-teps) ) return

      call wrecord(mtime,qname,ua,va,wa,tha,ppi,qa,tkea,ppx,qpten,qtten,qvten,qcten,domainlocx,domainlocy, &
                   nsl,tsk,tmn,tslb,xland,lu_index,mavail,znt,emiss,thc,albd)

      do while( nestwtim.le.(mtime+teps) )
        nestwtim = nestwtim + dble(nest_wfrq)
      enddo

      end subroutine nest_write_step

!-----------------------------------------------------------------------

      subroutine wsetup(mtime,restarted,xhref,xfref,yhref,yfref,zh,zf,th0,pi0,qname)

      double precision, intent(in) :: mtime
      logical, intent(in) :: restarted
      real, intent(in), dimension(1-ngxy:nx+ngxy+1) :: xhref,xfref
      real, intent(in), dimension(1-ngxy:ny+ngxy+1) :: yhref,yfref
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh,th0,pi0
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
      character(len=3), intent(in), dimension(maxq) :: qname

      integer :: margin,k,n,ncid,dimid,nold,nkeep
      real, dimension(nk) :: prof1,prof2
      real, dimension(nk+1) :: prof3
      double precision, allocatable, dimension(:) :: told
      logical :: have
#ifdef MPI
      integer :: ierr
#endif

      ! region:  cells that overlap [nest_wx1,nest_wx2] (and y), plus margin
      margin = ngxy+2
      gi1 = 1
      do while( gi1.lt.nx .and. xfref(gi1+1).le.nest_wx1 )
        gi1 = gi1+1
      enddo
      gi2 = nx
      do while( gi2.gt.1 .and. xfref(gi2).ge.nest_wx2 )
        gi2 = gi2-1
      enddo
      gj1 = 1
      do while( gj1.lt.ny .and. yfref(gj1+1).le.nest_wy1 )
        gj1 = gj1+1
      enddo
      gj2 = ny
      do while( gj2.gt.1 .and. yfref(gj2).ge.nest_wy2 )
        gj2 = gj2-1
      enddo
      gi1 = max(1,gi1-margin)
      gi2 = min(nx,gi2+margin)
      gj1 = max(1,gj1-margin)
      gj2 = min(ny,gj2+margin)
      wnx = gi2-gi1+1
      wny = gj2-gj1+1

      if( wnx.lt.2 .or. wny.lt.2 )then
        if(myid.eq.0) print *,'  nest_write:  output region must be at least 2 grid points wide '
        if(myid.eq.0) print *,'  nest_wx1,nest_wx2,nest_wy1,nest_wy2 = ',nest_wx1,nest_wx2,nest_wy1,nest_wy2
        call stopcm1
      endif

      do k=1,nk
        prof1(k) = zh(1,1,k)
        prof2(k) = th0(1,1,k)
      enddo
      do k=1,nk+1
        prof3(k) = zf(1,1,k)
      enddo

#ifdef NETCDF
      have = .false.
      if( myid.eq.0 .and. restarted ) inquire(file=nestfile,exist=have)
#ifdef MPI
      call MPI_BCAST(have,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
#endif

      ! next write time:  nest_wstart + n*nest_wfrq.  When appending to the
      ! file of an earlier run (restart), the first one after mtime, since
      ! earlier ones are already in the file; otherwise start now.
      if( mtime.lt.dble(nest_wstart)-teps )then
        nestwtim = dble(nest_wstart)
      elseif( .not. have )then
        nestwtim = mtime
      else
        nestwtim = dble(nest_wstart) + dble(nest_wfrq)*( aint( (mtime-dble(nest_wstart))/dble(nest_wfrq) + 1.0d-6 ) + 1.0d0 )
      endif

      IF( myid.eq.0 )THEN

        IF( have )THEN
          ! restart:  keep the records written up to this time
          call ncchk( nf90_open(nestfile,nf90_nowrite,ncid) )
          call ncchk( nf90_inq_dimid(ncid,'time',dimid) )
          call ncchk( nf90_inquire_dimension(ncid,dimid,len=nold) )
          call chkdim(ncid,'nxs',wnx)
          call chkdim(ncid,'nys',wny)
          call chkdim(ncid,'nzs',nk)
          nkeep = 0
          if( nold.gt.0 )then
            allocate( told(nold) )
            call ncchk( nf90_inq_varid(ncid,'time',dimid) )
            call ncchk( nf90_get_var(ncid,dimid,told) )
            do n=1,nold
              if( told(n).le.mtime+teps ) nkeep = n
            enddo
            deallocate( told )
          endif
          call ncchk( nf90_close(ncid) )
          ! (records after nkeep are overwritten as the run continues)
          wrec = nkeep
          print *
          print *,'  nest_write:  appending to ',nestfile,' after record ',wrec
          print *
        ELSE
          call wcreate(xhref,xfref,yhref,yfref,prof1,prof3,prof2,pi0,qname)
          wrec = 0
        ENDIF

        print *,'  nest_write:  region (global indices) i = ',gi1,gi2,'  j = ',gj1,gj2
        print *,'               x = ',xfref(gi1),xfref(gi2+1),'  y = ',yfref(gj1),yfref(gj2+1)
        print *,'               next write at t = ',nestwtim
        print *

      ENDIF
#ifdef MPI
      call MPI_BCAST(wrec,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
#endif
#else
      if(myid.eq.0) print *,'  nest_write=1 requires netCDF (-DNETCDF) '
      call stopcm1
#endif

      end subroutine wsetup

!-----------------------------------------------------------------------

#ifdef NETCDF
      subroutine wcreate(xhref,xfref,yhref,yfref,zhp,zfp,th0p,pi0,qname)

      real, intent(in), dimension(1-ngxy:nx+ngxy+1) :: xhref,xfref
      real, intent(in), dimension(1-ngxy:ny+ngxy+1) :: yhref,yfref
      real, intent(in), dimension(nk) :: zhp,th0p
      real, intent(in), dimension(nk+1) :: zfp
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: pi0
      character(len=3), intent(in), dimension(maxq) :: qname

      integer :: ncid,dt_,dxs,dxu,dys,dyv,dzs,dzw,n,k,dsl
      real, dimension(nk) :: pip

      call ncchk( nf90_create(nestfile,ior(nf90_clobber,nf90_64bit_offset),ncid) )
      call ncchk( nf90_def_dim(ncid,'time',nf90_unlimited,dt_) )
      call ncchk( nf90_def_dim(ncid,'nxs',wnx,dxs) )
      call ncchk( nf90_def_dim(ncid,'nxu',wnx+1,dxu) )
      call ncchk( nf90_def_dim(ncid,'nys',wny,dys) )
      call ncchk( nf90_def_dim(ncid,'nyv',wny+1,dyv) )
      call ncchk( nf90_def_dim(ncid,'nzs',nk,dzs) )
      call ncchk( nf90_def_dim(ncid,'nzw',nk+1,dzw) )

      call defv(ncid,'time',nf90_double,(/dt_/),'parent model time','s')
      ! motion of the parent domain (for moving nests)
      call defv(ncid,'umove',nf90_float,(/dt_/),'parent umove','m/s')
      call defv(ncid,'vmove',nf90_float,(/dt_/),'parent vmove','m/s')
      call defv(ncid,'domainlocx',nf90_double,(/dt_/),'parent domain x displacement since its t=0','m')
      call defv(ncid,'domainlocy',nf90_double,(/dt_/),'parent domain y displacement since its t=0','m')
      call defv(ncid,'xh',nf90_float,(/dxs/),'x of scalar points','m')
      call defv(ncid,'xf',nf90_float,(/dxu/),'x of u points','m')
      call defv(ncid,'yh',nf90_float,(/dys/),'y of scalar points','m')
      call defv(ncid,'yf',nf90_float,(/dyv/),'y of v points','m')
      call defv(ncid,'zh',nf90_float,(/dzs/),'height of scalar points','m')
      call defv(ncid,'zf',nf90_float,(/dzw/),'height of w points','m')
      call defv(ncid,'th0',nf90_float,(/dzs/),'base-state potential temperature','K')
      call defv(ncid,'pi0',nf90_float,(/dzs/),'base-state nondimensional pressure','')
      call defv(ncid,'u',nf90_float,(/dxu,dys,dzs,dt_/),'x velocity (grid relative)','m/s')
      call defv(ncid,'v',nf90_float,(/dxs,dyv,dzs,dt_/),'y velocity (grid relative)','m/s')
      call defv(ncid,'w',nf90_float,(/dxs,dys,dzw,dt_/),'vertical velocity','m/s')
      call defv(ncid,'th',nf90_float,(/dxs,dys,dzs,dt_/),'potential temperature perturbation','K')
      call defv(ncid,'pi',nf90_float,(/dxs,dys,dzs,dt_/),'nondimensional pressure perturbation','')
      if( imoist.eq.1 )then
        do n=1,numq
          call defv(ncid,'q_'//trim(qname(n)),nf90_float,(/dxs,dys,dzs,dt_/),'moisture variable '//trim(qname(n)),'')
        enddo
      endif
      if( idoles .and. iusetke )then
        call defv(ncid,'tke',nf90_float,(/dxs,dys,dzw,dt_/),'subgrid turbulence kinetic energy','m2/s2')
      endif
      ! terms carried from one time step to the next (used for the nest's
      ! initial conditions, so that it continues the parent exactly):
      if( wppx() )then
        call defv(ncid,'ppx',nf90_float,(/dxs,dys,dzs,dt_/),'pi-prime term saved for the next time step','')
      endif
      if( wdia() )then
        call defv(ncid,'qpten',nf90_float,(/dxs,dys,dzs,dt_/),'microphysics pi-prime tendency (eqtset=2)','1/s')
        call defv(ncid,'qtten',nf90_float,(/dxs,dys,dzs,dt_/),'microphysics theta tendency (eqtset=2)','K/s')
        call defv(ncid,'qvten',nf90_float,(/dxs,dys,dzs,dt_/),'microphysics qv tendency (eqtset=2)','1/s')
        call defv(ncid,'qcten',nf90_float,(/dxs,dys,dzs,dt_/),'microphysics qc tendency (eqtset=2)','1/s')
      endif

      if( wnsl.ge.1 )then
        ! surface fields (sfcmodel >= 1):  for the nest's initial surface
        ! (nest_sfc = 1), and for the cells a moving nest uncovers
        call ncchk( nf90_def_dim(ncid,'nsoil',wnsl,dsl) )
        call defv(ncid,'sfc_offx',nf90_double,(/dt_/),'surface fields of point i are the ground at x(i) + sfc_offx','m')
        call defv(ncid,'sfc_offy',nf90_double,(/dt_/),'surface fields of point j are the ground at y(j) + sfc_offy','m')
        call defv(ncid,'sfc_tsk',nf90_float,(/dxs,dys,dt_/),'skin temperature','K')
        call defv(ncid,'sfc_tmn',nf90_float,(/dxs,dys,dt_/),'deep soil temperature','K')
        call defv(ncid,'sfc_tslb',nf90_float,(/dxs,dys,dsl,dt_/),'soil temperature','K')
        call defv(ncid,'sfc_xland',nf90_float,(/dxs,dys,dt_/),'land (1) or water (2)','')
        call defv(ncid,'sfc_lu',nf90_float,(/dxs,dys,dt_/),'land use category','')
        call defv(ncid,'sfc_mavail',nf90_float,(/dxs,dys,dt_/),'moisture availability','')
        call defv(ncid,'sfc_znt',nf90_float,(/dxs,dys,dt_/),'roughness length','m')
        call defv(ncid,'sfc_emiss',nf90_float,(/dxs,dys,dt_/),'surface emissivity','')
        call defv(ncid,'sfc_thc',nf90_float,(/dxs,dys,dt_/),'thermal inertia','')
        call defv(ncid,'sfc_albd',nf90_float,(/dxs,dys,dt_/),'surface albedo','')
        call ncchk( nf90_put_att(ncid,nf90_global,'sfc_landonly',0) )
      endif
      call ncchk( nf90_put_att(ncid,nf90_global,'cm1_nest_version',2) )
      call ncchk( nf90_put_att(ncid,nf90_global,'nx_parent',nx) )
      call ncchk( nf90_put_att(ncid,nf90_global,'ny_parent',ny) )
      call ncchk( nf90_put_att(ncid,nf90_global,'i1_parent',gi1) )
      call ncchk( nf90_put_att(ncid,nf90_global,'j1_parent',gj1) )
      call ncchk( nf90_put_att(ncid,nf90_global,'umove',umove) )
      call ncchk( nf90_put_att(ncid,nf90_global,'vmove',vmove) )
      call ncchk( nf90_put_att(ncid,nf90_global,'automove',automove) )
      call ncchk( nf90_put_att(ncid,nf90_global,'ztop',maxz) )
      call ncchk( nf90_put_att(ncid,nf90_global,'ptype',ptype) )
      call ncchk( nf90_enddef(ncid) )

      call putv(ncid,'xh',xhref(gi1:gi2))
      call putv(ncid,'xf',xfref(gi1:gi2+1))
      call putv(ncid,'yh',yhref(gj1:gj2))
      call putv(ncid,'yf',yfref(gj1:gj2+1))
      call putv(ncid,'zh',zhp)
      call putv(ncid,'zf',zfp)
      call putv(ncid,'th0',th0p)
      do k=1,nk
        pip(k) = pi0(1,1,k)
      enddo
      call putv(ncid,'pi0',pip)
      call ncchk( nf90_close(ncid) )

      end subroutine wcreate

      subroutine defv(ncid,name,xtype,dims,lname,units)
      integer, intent(in) :: ncid,xtype
      character(len=*), intent(in) :: name,lname,units
      integer, intent(in), dimension(:) :: dims
      integer :: vid
      call ncchk( nf90_def_var(ncid,name,xtype,dims,vid) )
      call ncchk( nf90_put_att(ncid,vid,'long_name',lname) )
      if( len_trim(units).gt.0 ) call ncchk( nf90_put_att(ncid,vid,'units',units) )
      end subroutine defv

      subroutine putv(ncid,name,a)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      real, intent(in), dimension(:) :: a
      integer :: vid
      call ncchk( nf90_inq_varid(ncid,name,vid) )
      call ncchk( nf90_put_var(ncid,vid,a) )
      end subroutine putv

      subroutine chkdim(ncid,name,n)
      integer, intent(in) :: ncid,n
      character(len=*), intent(in) :: name
      integer :: did,len
      call ncchk( nf90_inq_dimid(ncid,name,did) )
      call ncchk( nf90_inquire_dimension(ncid,did,len=len) )
      if( len.ne.n )then
        print *,'  nest_write:  existing ',nestfile,' has ',name,' = ',len,', expected ',n
        print *,'  (the output region or grid changed?  remove the file to start a new one)'
        call stopcm1
      endif
      end subroutine chkdim

      subroutine ncchk(status)
      integer, intent(in) :: status
      if( status.ne.nf90_noerr )then
        print *,'  nest:  netcdf error with ',nestfile,':  ',trim(nf90_strerror(status))
        call stopcm1
      endif
      end subroutine ncchk
#endif

!-----------------------------------------------------------------------

      subroutine wrecord(mtime,qname,ua,va,wa,tha,ppi,qa,tkea,ppx,qpten,qtten,qvten,qcten,domainlocx,domainlocy, &
                         nsl,tsk,tmn,tslb,xland,lu_index,mavail,znt,emiss,thc,albd)

      double precision, intent(in) :: mtime
      double precision, intent(in) :: domainlocx,domainlocy
      integer, intent(in) :: nsl
      real, intent(in), dimension(ib:ie,jb:je) :: tsk,xland,znt
      real, intent(in), dimension(ibl:iel,jbl:jel) :: tmn,mavail,emiss,thc,albd
      real, intent(in), dimension(ibl:iel,jbl:jel,nsl) :: tslb
      integer, intent(in), dimension(ibl:iel,jbl:jel) :: lu_index
      character(len=3), intent(in), dimension(maxq) :: qname
      real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua
      real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: wa
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: tha,ppi
      real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qa
      real, intent(in), dimension(ibt:iet,jbt:jet,kbt:ket) :: tkea
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: ppx
      real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem) :: qpten,qtten,qvten,qcten

      integer :: ncid,vid,n
      real, allocatable, dimension(:,:,:) :: buf
      logical :: wsfc
      double precision :: offx,offy

      wrec = wrec+1

#ifdef NETCDF
      if( myid.eq.0 )then
        call ncchk( nf90_open(nestfile,nf90_write,ncid) )
        call ncchk( nf90_inq_varid(ncid,'time',vid) )
        call ncchk( nf90_put_var(ncid,vid,(/mtime/),start=(/wrec/),count=(/1/)) )
        ! parent motion (not in files from older versions, appended on restart)
        if( nf90_inq_varid(ncid,'domainlocx',vid).eq.nf90_noerr )then
          call ncchk( nf90_inq_varid(ncid,'umove',vid) )
          call ncchk( nf90_put_var(ncid,vid,(/umove/),start=(/wrec/),count=(/1/)) )
          call ncchk( nf90_inq_varid(ncid,'vmove',vid) )
          call ncchk( nf90_put_var(ncid,vid,(/vmove/),start=(/wrec/),count=(/1/)) )
          call ncchk( nf90_inq_varid(ncid,'domainlocx',vid) )
          call ncchk( nf90_put_var(ncid,vid,(/domainlocx/),start=(/wrec/),count=(/1/)) )
          call ncchk( nf90_inq_varid(ncid,'domainlocy',vid) )
          call ncchk( nf90_put_var(ncid,vid,(/domainlocy/),start=(/wrec/),count=(/1/)) )
        endif
        print *,'  nest_write:  record ',wrec,' at t = ',mtime
      endif

      ! surface fields (when the file has them)
      wsfc = .false.
      if( myid.eq.0 ) wsfc = ( nf90_inq_varid(ncid,'sfc_tsk',vid).eq.nf90_noerr )
#ifdef MPI
      call MPI_BCAST(wsfc,1,MPI_LOGICAL,0,MPI_COMM_WORLD,n)
#endif
      if( wsfc .and. wnsl.ge.1 )then
        ! position of the surface fields:  whole cells (sfc_shift), or
        ! moving with the domain
        if( sfc_shift )then
          offx = dble(dx)*dble(nshx)
          offy = dble(dy)*dble(nshy)
        else
          offx = domainlocx
          offy = domainlocy
        endif
        if( myid.eq.0 )then
          call ncchk( nf90_inq_varid(ncid,'sfc_offx',vid) )
          call ncchk( nf90_put_var(ncid,vid,(/offx/),start=(/wrec/),count=(/1/)) )
          call ncchk( nf90_inq_varid(ncid,'sfc_offy',vid) )
          call ncchk( nf90_put_var(ncid,vid,(/offy/),start=(/wrec/),count=(/1/)) )
        endif
        allocate( buf(wnx,wny,1) )
        call gath(tsk,ib,ie,jb,je,1,1,0,0,1,buf,ncid,'sfc_tsk',.true.)
        call gath(tmn,ibl,iel,jbl,jel,1,1,0,0,1,buf,ncid,'sfc_tmn',.true.)
        call gath(xland,ib,ie,jb,je,1,1,0,0,1,buf,ncid,'sfc_xland',.true.)
        call gath(real(lu_index),ibl,iel,jbl,jel,1,1,0,0,1,buf,ncid,'sfc_lu',.true.)
        call gath(mavail,ibl,iel,jbl,jel,1,1,0,0,1,buf,ncid,'sfc_mavail',.true.)
        call gath(znt,ib,ie,jb,je,1,1,0,0,1,buf,ncid,'sfc_znt',.true.)
        call gath(emiss,ibl,iel,jbl,jel,1,1,0,0,1,buf,ncid,'sfc_emiss',.true.)
        call gath(thc,ibl,iel,jbl,jel,1,1,0,0,1,buf,ncid,'sfc_thc',.true.)
        call gath(albd,ibl,iel,jbl,jel,1,1,0,0,1,buf,ncid,'sfc_albd',.true.)
        deallocate( buf )
        allocate( buf(wnx,wny,nsl) )
        call gath(tslb,ibl,iel,jbl,jel,1,nsl,0,0,nsl,buf,ncid,'sfc_tslb')
        deallocate( buf )
      endif

      allocate( buf(wnx+1,wny,nk) )
      call gath(ua,ib,ie+1,jb,je,kb,ke,1,0,nk,buf,ncid,'u')
      deallocate( buf )
      allocate( buf(wnx,wny+1,nk) )
      call gath(va,ib,ie,jb,je+1,kb,ke,0,1,nk,buf,ncid,'v')
      deallocate( buf )
      allocate( buf(wnx,wny,nk+1) )
      call gath(wa,ib,ie,jb,je,kb,ke+1,0,0,nk+1,buf,ncid,'w')
      if( idoles .and. iusetke )then
        call gath(tkea,ibt,iet,jbt,jet,kbt,ket,0,0,nk+1,buf,ncid,'tke')
      endif
      deallocate( buf )
      allocate( buf(wnx,wny,nk) )
      call gath(tha,ib,ie,jb,je,kb,ke,0,0,nk,buf,ncid,'th')
      call gath(ppi,ib,ie,jb,je,kb,ke,0,0,nk,buf,ncid,'pi')
      if( imoist.eq.1 )then
        do n=1,numq
          call gath(qa(ibm,jbm,kbm,n),ibm,iem,jbm,jem,kbm,kem,0,0,nk,buf,ncid,'q_'//trim(qname(n)))
        enddo
      endif
      if( wppx() ) call gath(ppx,ib,ie,jb,je,kb,ke,0,0,nk,buf,ncid,'ppx')
      if( wdia() )then
        call gath(qpten,ibm,iem,jbm,jem,kbm,kem,0,0,nk,buf,ncid,'qpten')
        call gath(qtten,ibm,iem,jbm,jem,kbm,kem,0,0,nk,buf,ncid,'qtten')
        call gath(qvten,ibm,iem,jbm,jem,kbm,kem,0,0,nk,buf,ncid,'qvten')
        call gath(qcten,ibm,iem,jbm,jem,kbm,kem,0,0,nk,buf,ncid,'qcten')
      endif
      deallocate( buf )

      if( myid.eq.0 ) call ncchk( nf90_close(ncid) )
#endif

      end subroutine wrecord

!-----------------------------------------------------------------------
!  Collect the region of one field on processor 0 and write it.
!  su/sv = 1 for u/v staggering.  Each point is owned by one processor
!  (a face shared by two processors belongs to the west/south one), so
!  the sum over processors is exact.

      subroutine gath(a,ia1,ia2,ja1,ja2,ka1,ka2,su,sv,nkv,buf,ncid,name,twod)

      integer, intent(in) :: ia1,ia2,ja1,ja2,ka1,ka2,su,sv,nkv,ncid
      real, intent(in), dimension(ia1:ia2,ja1:ja2,ka1:ka2) :: a
      real, intent(inout), dimension(wnx+su,wny+sv,nkv) :: buf
      character(len=*), intent(in) :: name
      ! a (x,y,time) variable
      logical, intent(in), optional :: twod

      integer :: i,j,k,i2,j2,ii,jj,vid
#ifdef MPI
      integer :: ierr
#endif

      buf = 0.0
      i2 = ni
      if( su.eq.1 .and. ibe.eq.1 ) i2 = ni+1
      j2 = nj
      if( sv.eq.1 .and. ibn.eq.1 ) j2 = nj+1

      do k=1,nkv
      do j=1,j2
        jj = myj1+j-1-gj1+1
        if( jj.ge.1 .and. jj.le.wny+sv )then
          do i=1,i2
            ii = myi1+i-1-gi1+1
            if( ii.ge.1 .and. ii.le.wnx+su ) buf(ii,jj,k) = a(i,j,k)
          enddo
        endif
      enddo
      enddo

#ifdef MPI
      if( myid.eq.0 )then
        call MPI_REDUCE(MPI_IN_PLACE,buf,size(buf),MPI_REAL,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      else
        call MPI_REDUCE(buf,buf,size(buf),MPI_REAL,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      endif
#endif

#ifdef NETCDF
      if( myid.eq.0 )then
        call ncchk( nf90_inq_varid(ncid,name,vid) )
        if( present(twod) )then
          call ncchk( nf90_put_var(ncid,vid,buf(:,:,1),start=(/1,1,wrec/),count=(/wnx+su,wny+sv,1/)) )
        else
          call ncchk( nf90_put_var(ncid,vid,buf,start=(/1,1,1,wrec/),count=(/wnx+su,wny+sv,nkv,1/)) )
        endif
      endif
#endif

      end subroutine gath

!-----------------------------------------------------------------------
!  Nest:  read the file header, set up interpolation and relaxation
!-----------------------------------------------------------------------

      subroutine nest_read_init(dt,xh,xf,yh,yf,xfref,yfref,zh,zf,th0,pi0,qname,sigma,sigmaf)

      real, intent(in) :: dt
      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(ib:ie+1) :: xf
      real, intent(in), dimension(jb:je) :: yh
      real, intent(in), dimension(jb:je+1) :: yf
      real, intent(in), dimension(1-ngxy:nx+ngxy+1) :: xfref
      real, intent(in), dimension(1-ngxy:ny+ngxy+1) :: yfref
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh,th0,pi0
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
      character(len=3), intent(in), dimension(maxq) :: qname
      real, intent(in), dimension(kb:ke) :: sigma
      real, intent(in), dimension(kb:ke+1) :: sigmaf

      integer :: i,j,k,n,ncid,vid,gi,gj,nr,kn,iterr
      real :: pzt,distx,disty,maxdth,maxdpi,zr,thr,pir,wn,pdxm
      real, dimension(nk) :: zcol
      logical :: ok,ok2
#ifdef MPI
      integer :: ierr
#endif

      if( nest_read.ne.1 ) return
      if( ext_read.eq.1 ) nestrfile = 'cm1ext.nc'

#ifndef NETCDF
      if(myid.eq.0) print *,'  nest_read=1 requires netCDF (-DNETCDF) '
      call stopcm1
#else

      !---------------------------------------------
      ! header (processor 0), then broadcast

      allocate( qhas(max(1,numq)), qnm(max(1,numq)) )
      qhas = .false.
      qnm = '   '
      do n=1,numq
        qnm(n) = qname(n)
      enddo
      tkehas = .false.
      ppxhas = .false.
      diahas = .false.

      IF( myid.eq.0 )THEN
        inquire(file=trim(nestrfile),exist=ok)
        if( .not. ok )then
          print *
          print *,'  nest_read=1:  cannot find ',trim(nestrfile),' (written by the parent run with nest_write=1)'
          print *
          call stopcm1
        endif
        call ncchk( nf90_open(trim(nestrfile),nf90_nowrite,ncid) )
        call getdim(ncid,'nxs',pnx)
        call getdim(ncid,'nys',pny)
        call getdim(ncid,'nzs',pnz)
        call getdim(ncid,'time',pnrec)
        call ncchk( nf90_get_att(ncid,nf90_global,'umove',pum) )
        call ncchk( nf90_get_att(ncid,nf90_global,'vmove',pvm) )
        ! parent automove (files from older versions:  none)
        if( nf90_get_att(ncid,nf90_global,'automove',pauto).ne.nf90_noerr ) pauto = 0
        call ncchk( nf90_get_att(ncid,nf90_global,'ztop',pzt) )
        ! cm1ext.nc on terrain-following levels (ext_terrain = 1)
        if( nf90_get_att(ncid,nf90_global,'ext_terrain',iterr).ne.nf90_noerr ) iterr = 0
        nterr = ( iterr.eq.1 )
        if( imoist.eq.1 )then
          do n=1,numq
            qhas(n) = ( nf90_inq_varid(ncid,'q_'//trim(qname(n)),vid).eq.nf90_noerr )
          enddo
        endif
        if( idoles .and. iusetke )then
          tkehas = ( nf90_inq_varid(ncid,'tke',vid).eq.nf90_noerr )
        endif
        ppxhas = wppx() .and. ( nf90_inq_varid(ncid,'ppx',vid).eq.nf90_noerr )
        diahas = wdia() .and. ( nf90_inq_varid(ncid,'qpten',vid).eq.nf90_noerr )
      ENDIF

#ifdef MPI
      call MPI_BCAST(pnx  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pny  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pnz  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pnrec,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pum  ,1,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pvm  ,1,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pauto,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pzt  ,1,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(nterr,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(qhas ,max(1,numq),MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(tkehas,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(ppxhas,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(diahas,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
#endif

      allocate( pxh(pnx), pxf(pnx+1), pyh(pny), pyf(pny+1), pzh(pnz), pzf(pnz+1) )
      allocate( pth0(pnz), ppi0(pnz), ptime(max(1,pnrec)) )

      if( myid.eq.0 )then
        call getv(ncid,'xh',pxh)
        call getv(ncid,'xf',pxf)
        call getv(ncid,'yh',pyh)
        call getv(ncid,'yf',pyf)
        call getv(ncid,'zh',pzh)
        call getv(ncid,'zf',pzf)
        call getv(ncid,'th0',pth0)
        call getv(ncid,'pi0',ppi0)
        if( pnrec.gt.0 )then
          call ncchk( nf90_inq_varid(ncid,'time',vid) )
          call ncchk( nf90_get_var(ncid,vid,ptime(1:pnrec)) )
        endif
        call ncchk( nf90_close(ncid) )
      endif

#ifdef MPI
      call MPI_BCAST(pxh,pnx  ,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pxf,pnx+1,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pyh,pny  ,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pyf,pny+1,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pzh,pnz  ,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pzf,pnz+1,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pth0,pnz ,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(ppi0,pnz ,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(ptime,max(1,pnrec),MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
#endif

      !---------------------------------------------
      ! checks

      if( pnrec.lt.1 )then
        if(myid.eq.0) print *,'  nest_read:  ',trim(nestrfile),' has no records '
        call stopcm1
      endif
      call read_motion()
      call sfc_read_init()
      ! the nest moves relative to the parent when its umove,vmove differ
      ! from the parent's, or either one uses automove
      nest_moving = ( automove.ne.0 .or. pauto.ne.0 .or. pmotvar .or.      &
                      abs(pum-umove).gt.1.0e-4 .or. abs(pvm-vmove).gt.1.0e-4 )
      if( nterr .neqv. (ext_read.eq.1 .and. ext_terrain.ge.1) )then
        if(myid.eq.0) print *,'  nest_read:  ',trim(nestrfile),' was written with ext_terrain = 1:  ',nterr,  &
                              ',  but this run has terrain from the external data:  ',(ext_read.eq.1 .and. ext_terrain.ge.1)
        call stopcm1
      endif
      if( maxz.gt.pzt+1.0e-3*max(1.0,pzt) )then
        if(myid.eq.0) print *,'  nest_read:  nest top (',maxz,') is above the parent top (',pzt,')'
        call stopcm1
      endif

      if( nest_t0.lt.0.0 )then
        t0 = ptime(1)
      else
        t0 = dble(nest_t0)
      endif
      nest_toff = t0
      if( t0.lt.ptime(1)-teps )then
        if(myid.eq.0) print *,'  nest_read:  nest_t0 = ',t0,' is before the first parent record (',ptime(1),')'
        call stopcm1
      endif

      !---------------------------------------------
      ! horizontal positions (parent coordinates) and weights

      xorg = dble(xfref(1))
      yorg = dble(yfref(1))

      allocate( ixs(ib:ie), wxs(ib:ie), ixu(ib:ie+1), wxu(ib:ie+1) )
      allocate( jys(jb:je), wys(jb:je), jyv(jb:je+1), wyv(jb:je+1) )
      allocate( kzs(nk), wzs(nk), kzw(nk+1), wzw(nk+1), dth(nk), dpi(nk) )
      allocate( cxh(ib:ie), cxf(ib:ie+1), cyh(jb:je), cyf(jb:je+1) )
      cxh = xh
      cxf = xf
      cyh = yh
      cyf = yf
      cxw = xfref(1)
      cxe = xfref(nx+1)
      cys = yfref(1)
      cyn = yfref(ny+1)

      ! the nest's position at its t=0
      ok = .true.
      call set_weights(0.0d0,0.0d0,ok)

#ifdef MPI
      call MPI_ALLREDUCE(MPI_IN_PLACE,ok,1,MPI_LOGICAL,MPI_LAND,MPI_COMM_WORLD,ierr)
#endif
      if( .not. ok )then
        if(myid.eq.0)then
          print *
          print *,'  nest_read:  the nest grid (including its ',ngxy,' ghost points) is not inside the parent data '
          print *,'    nest, parent coords:  x = ',nest_x0-ngxy*dx,' to ',nest_x0+(maxx-minx)+ngxy*dx
          print *,'                          y = ',nest_y0-ngxy*dy,' to ',nest_y0+(maxy-miny)+ngxy*dy
          print *,'    parent data:          x = ',pxh(1),' to ',pxh(pnx)
          print *,'                          y = ',pyh(1),' to ',pyh(pny)
          print *,'    (enlarge nest_wx1..nest_wy2 in the parent run, or move/shrink the nest) '
          print *
        endif
        call stopcm1
      endif

      ! margin of the parent regions kept by a moving nest:  about the
      ! distance moved in 10 parent records at 1 m/s (they are reloaded
      ! when the nest moves past it)
      pdxm = min( pxh(min(2,pnx))-pxh(1) , pyh(min(2,pny))-pyh(1) )
      if( pnx.lt.2 .or. pny.lt.2 .or. pdxm.le.0.0 ) pdxm = max(dx,dy)
      pmg = 4
      if( pnrec.ge.2 ) pmg = 4 + min( 20 , ceiling( 10.0*real(ptime(2)-ptime(1))/pdxm ) )

      ! vertical (clamped at the ends):
    IF( nterr )THEN
      ! the same terrain-following levels:  the parent data at each
      ! level are full theta, pi;  the base state of each column is
      ! subtracted from them (load_rec, reinterp)
      do k=1,nk
        call findw(pnz,pzh,dble(sigma(k)),kzs(k),wzs(k),ok)
      enddo
      do k=1,nk+1
        call findw(pnz+1,pzf,dble(sigmaf(k)),kzw(k),wzw(k),ok)
      enddo
      allocate( th0n(ib:ie,jb:je,nk), pi0n(ib:ie,jb:je,nk) )
      allocate( nsig(nk), nsigf(nk+1) )
      nsig(1:nk) = sigma(1:nk)
      nsigf(1:nk+1) = sigmaf(1:nk+1)
      do k=1,nk
      do j=jb,je
      do i=ib,ie
        th0n(i,j,k) = th0(i,j,k)
        pi0n(i,j,k) = pi0(i,j,k)
      enddo
      enddo
      enddo
      dth = 0.0
      dpi = 0.0
      maxdth = 0.0
      maxdpi = 0.0
    ELSE
      do k=1,nk
        call findw(pnz,pzh,dble(zh(1,1,k)),kzs(k),wzs(k),ok)
      enddo
      do k=1,nk+1
        call findw(pnz+1,pzf,dble(zf(1,1,k)),kzw(k),wzw(k),ok)
      enddo

      do k=1,nk
        zcol(k) = zh(1,1,k)
      enddo
      ok2 = .true.
      ! base-state differences, so that totals match the parent.  Below the
      ! lowest (above the highest) parent level, the difference at that
      ! level is used, so the nest keeps its own base-state profile there
      ! (with the parent's perturbations at that level).
      maxdth = 0.0
      maxdpi = 0.0
      do k=1,nk
        zr = zh(1,1,k)
        if( zr.lt.pzh(1) .or. zr.gt.pzh(pnz) )then
          zr = max( pzh(1) , min( pzh(pnz) , zr ) )
          ! nest base state at height zr
          call findw(nk,zcol,dble(zr),kn,wn,ok2)
          thr = (1.0-wn)*th0(1,1,kn)+wn*th0(1,1,kn+1)
          pir = (1.0-wn)*pi0(1,1,kn)+wn*pi0(1,1,kn+1)
        else
          thr = th0(1,1,k)
          pir = pi0(1,1,k)
        endif
        dth(k) = ((1.0-wzs(k))*pth0(kzs(k))+wzs(k)*pth0(kzs(k)+1)) - thr
        dpi(k) = ((1.0-wzs(k))*ppi0(kzs(k))+wzs(k)*ppi0(kzs(k)+1)) - pir
        maxdth = max(maxdth,abs(dth(k)))
        maxdpi = max(maxdpi,abs(dpi(k)))
      enddo
    ENDIF

      !---------------------------------------------
      ! relaxation shapes:  1 at the boundary, 0 at nest_nrelax cells

      allocate( shs(ib:ie,jb:je), shu(ib:ie+1,jb:je), shv(ib:ie,jb:je+1) )
      allocate( shz(nk), shzw(nk+1) )
      nr = max(0,nest_nrelax)
      do j=jb,je
        gj = myj1+j-1
        disty = min( gj-0.5 , ny-gj+0.5 )
        do i=ib,ie
          gi = myi1+i-1
          distx = min( gi-0.5 , nx-gi+0.5 )
          shs(i,j) = ramp( min(distx,disty) , nr )
        enddo
        do i=ib,ie+1
          gi = myi1+i-1
          distx = min( real(gi-1) , real(nx+1-gi) )
          shu(i,j) = ramp( min(distx,disty) , nr )
        enddo
      enddo
      do j=jb,je+1
        gj = myj1+j-1
        disty = min( real(gj-1) , real(ny+1-gj) )
        do i=ib,ie
          gi = myi1+i-1
          distx = min( gi-0.5 , nx-gi+0.5 )
          shv(i,j) = ramp( min(distx,disty) , nr )
        enddo
      enddo
      do k=1,nk
        shz(k) = zramp( zh(1,1,k) )
      enddo
      do k=1,nk+1
        shzw(k) = zramp( zf(1,1,k) )
      enddo
      if( nterr )then
        ! (height above the ground where zs = 0)
        do k=1,nk
          shz(k) = zramp( sigma(k) )
        enddo
        do k=1,nk+1
          shzw(k) = zramp( sigmaf(k) )
        enddo
      endif

      !---------------------------------------------
      ! storage for parent records on the nest grid

      allocate( bu(ib:ie+1,jb:je,nk,nslot), bv(ib:ie,jb:je+1,nk,nslot) )
      allocate( bw(ib:ie,jb:je,nk+1,nslot), bt(ib:ie,jb:je,nk,nslot), bp(ib:ie,jb:je,nk,nslot) )
      allocate( bq(ib:ie,jb:je,nk,max(1,numq),nslot) )
      if( nterr .and. ext_dem )then
        allocate( dsT0(ib:ie,jb:je,nslot), dsT1(ib:ie,jb:je,nslot), dsq0(ib:ie,jb:je,nslot),  &
                  dsq1(ib:ie,jb:je,nslot), dsp0(ib:ie,jb:je,nslot), dsp1(ib:ie,jb:je,nslot) )
        dsT0 = 0.0
        dsT1 = 0.0
        dsq0 = 0.0
        dsq1 = 0.0
        dsp0 = p00
        dsp1 = p00
      endif
      if( tkehas )then
        allocate( bk(ib:ie,jb:je,nk+1,nslot) )
      else
        allocate( bk(1,1,1,1) )
      endif
      allocate( bnw(jb:je,nk,nslot), bne(jb:je,nk,nslot), bns(ib:ie,nk,nslot), bnn(ib:ie,nk,nslot) )
      srec = 0
      stim = -1.0d30
      rready = .true.

      if( myid.eq.0 )then
        print *
        print *,'  nest_read:  ',trim(nestrfile),':  ',pnrec,' records, parent t = ',ptime(1),' to ',ptime(pnrec)
        print *,'    parent data  x = ',pxh(1),pxh(pnx),'  y = ',pyh(1),pyh(pny),'  nz = ',pnz
        print *,'    nest corner (parent coords) = ',nest_x0,nest_y0,'   parent time at nest t=0:  ',t0
        if( nest_moving )then
          print *,'    MOVING nest:  nest umove,vmove = ',umove,vmove,'  automove = ',automove
          print *,'                  parent umove,vmove = ',pum,pvm,'  parent automove = ',pauto
          print *,'                  stored parent regions:  margin of ',pmg,' parent points '
        endif
        print *,'    relaxation zone = ',nr,' cells,  nest_taubdy = ',nest_taubdy,'  nest_sbc = ',nest_sbc
        if( psfc )then
          print *,'    surface fields in the parent data (soil levels ',pnsl,', land only ',plandonly,')'
        else
          print *,'    no surface fields in the parent data '
        endif
        if( sfc_shift ) print *,'    surface fields follow the ground by whole-cell shifts (sfc_shift) '
        if( nest_znudge.gt.0.0 ) print *,'    nudging above z = ',nest_znudge,' (ramp ',nest_dznudge,' m), nest_tautop = ',nest_tautop
        if( nterr )then
          print *,'    terrain-following levels (ext_terrain = 1):  full theta, pi minus the base state of each column'
        else
          print *,'    max base-state difference (parent - nest):  th0 = ',maxdth,'  pi0 = ',maxdpi
        endif
        if( imoist.eq.1 )then
          do n=1,numq
            if( .not. qhas(n) ) print *,'    note:  ',qname(n),' is not in the parent data (open-boundary treatment) '
          enddo
        endif
        if( idoles .and. iusetke .and. (.not. tkehas) ) print *,'    note:  no TKE in the parent data (open-boundary treatment) '
        print *
      endif

#endif

      end subroutine nest_read_init

!-----------------------------------------------------------------------

      logical function wppx()
      ! ppx (pi' term carried to the next time step) exists for these solvers:
      wppx = ( psolver.eq.2 .or. psolver.eq.3 .or. psolver.eq.7 )
      end function wppx

      logical function wdia()
      ! diabatic tendencies carried to the next time step (eqtset=2):
      wdia = ( imoist.eq.1 .and. eqtset.eq.2 .and. ptype.ge.1 )
      end function wdia

      real function ramp(dist,nr)
      real, intent(in) :: dist
      integer, intent(in) :: nr
      if( nr.le.0 )then
        ramp = 0.0
      else
        ramp = max( 0.0 , 1.0-dist/float(nr) )
      endif
      end function ramp

      real function zramp(z)
      real, intent(in) :: z
      real, parameter :: pi = 3.14159265358979
      zramp = 0.0
      if( nest_znudge.gt.0.0 .and. nest_tautop.gt.0.0 )then
        if( z.ge.nest_znudge+max(0.0,nest_dznudge) )then
          zramp = 1.0
        elseif( z.gt.nest_znudge )then
          zramp = sin( 0.5*pi*(z-nest_znudge)/nest_dznudge )**2
        endif
      endif
      end function zramp

!-----------------------------------------------------------------------
!  Interpolation index and weight:  value = (1-w)*p(idx) + w*p(idx+1).
!  Outside [p(1),p(n)] the end value is used, and ok is set to false.

      subroutine findw(n,p,x,idx,w,ok)
      integer, intent(in) :: n
      real, intent(in), dimension(n) :: p
      double precision, intent(in) :: x
      integer, intent(out) :: idx
      real, intent(out) :: w
      logical, intent(inout) :: ok
      integer :: lo,hi,mid

      if( x.lt.dble(p(1)) )then
        idx = 1
        w = 0.0
        if( x.lt.dble(p(1))-1.0d-3 ) ok = .false.
      elseif( x.ge.dble(p(n)) )then
        idx = n-1
        w = 1.0
        if( x.gt.dble(p(n))+1.0d-3 ) ok = .false.
      else
        lo = 1
        hi = n
        do while( hi-lo.gt.1 )
          mid = (lo+hi)/2
          if( dble(p(mid)).le.x )then
            lo = mid
          else
            hi = mid
          endif
        enddo
        idx = lo
        w = sngl( (x-dble(p(lo)))/(dble(p(lo+1))-dble(p(lo))) )
      endif

      end subroutine findw


!-----------------------------------------------------------------------
!  Horizontal interpolation indices and weights for the nest displaced
!  by (rx,ry) from its starting position (parent frame).  ok is set to
!  false where a point is outside the parent data.

      subroutine set_weights(rx,ry,ok)

      double precision, intent(in) :: rx,ry
      logical, intent(inout) :: ok
      integer :: i,j
      double precision :: x

      do i=ib,ie
        x = dble(nest_x0)+(dble(cxh(i))-xorg)+rx
        call findw(pnx,pxh,x,ixs(i),wxs(i),ok)
      enddo
      do i=ib,ie+1
        x = dble(nest_x0)+(dble(cxf(i))-xorg)+rx
        call findw(pnx+1,pxf,x,ixu(i),wxu(i),ok)
      enddo
      do j=jb,je
        x = dble(nest_y0)+(dble(cyh(j))-yorg)+ry
        call findw(pny,pyh,x,jys(j),wys(j),ok)
      enddo
      do j=jb,je+1
        x = dble(nest_y0)+(dble(cyf(j))-yorg)+ry
        call findw(pny+1,pyf,x,jyv(j),wyv(j),ok)
      enddo
      ! boundary faces:
      call findw(pnx+1,pxf,dble(nest_x0)+(dble(cxw)-xorg)+rx,ixbw(1),wxbw(1),ok)
      call findw(pnx+1,pxf,dble(nest_x0)+(dble(cxe)-xorg)+rx,ixbe(1),wxbe(1),ok)
      call findw(pny+1,pyf,dble(nest_y0)+(dble(cys)-yorg)+ry,jybs(1),wybs(1),ok)
      call findw(pny+1,pyf,dble(nest_y0)+(dble(cyn)-yorg)+ry,jybn(1),wybn(1),ok)

      end subroutine set_weights

!-----------------------------------------------------------------------
!  Parent motion per record (pnrec records):  umove, vmove, and the
!  displacement of its domain.  Files from older versions (and cm1ext.nc)
!  have only the constant umove,vmove (global attributes).

      subroutine read_motion()

      integer :: ncid,vid,r
      logical :: have
#ifdef MPI
      integer :: ierr
#endif

      if( allocated(pumr) ) deallocate( pumr, pvmr, pdlx, pdly )
      allocate( pumr(pnrec), pvmr(pnrec), pdlx(pnrec), pdly(pnrec) )
      have = .false.
#ifdef NETCDF
      if( myid.eq.0 )then
        call ncchk( nf90_open(trim(nestrfile),nf90_nowrite,ncid) )
        have = ( nf90_inq_varid(ncid,'domainlocx',vid).eq.nf90_noerr )
        if( have )then
          call ncchk( nf90_get_var(ncid,vid,pdlx,start=(/1/),count=(/pnrec/)) )
          call ncchk( nf90_inq_varid(ncid,'domainlocy',vid) )
          call ncchk( nf90_get_var(ncid,vid,pdly,start=(/1/),count=(/pnrec/)) )
          call ncchk( nf90_inq_varid(ncid,'umove',vid) )
          call ncchk( nf90_get_var(ncid,vid,pumr,start=(/1/),count=(/pnrec/)) )
          call ncchk( nf90_inq_varid(ncid,'vmove',vid) )
          call ncchk( nf90_get_var(ncid,vid,pvmr,start=(/1/),count=(/pnrec/)) )
        endif
        call ncchk( nf90_close(ncid) )
      endif
#endif
#ifdef MPI
      call MPI_BCAST(have,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      if( have )then
        call MPI_BCAST(pdlx,pnrec,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call MPI_BCAST(pdly,pnrec,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call MPI_BCAST(pumr,pnrec,MPI_REAL,0,MPI_COMM_WORLD,ierr)
        call MPI_BCAST(pvmr,pnrec,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      endif
#endif
      if( .not. have )then
        do r=1,pnrec
          pumr(r) = pum
          pvmr(r) = pvm
          pdlx(r) = dble(pum)*ptime(r)
          pdly(r) = dble(pvm)*ptime(r)
        enddo
      endif
      do r=1,pnrec
        if( pumr(r).ne.pumr(1) .or. pvmr(r).ne.pvmr(1) ) pmotvar = .true.
      enddo
      if( pnrec.ge.1 .and. .not. pmotvar )then
        ! (records written with automove may still be constant)
        pum = pumr(1)
        pvm = pvmr(1)
      endif

      end subroutine read_motion

!-----------------------------------------------------------------------
!  Parent displacement at parent time tp (linear between records;
!  constant velocity beyond the ends)

      double precision function pdisp(tp,d,um)

      double precision, intent(in) :: tp
      double precision, intent(in), dimension(pnrec) :: d
      real, intent(in), dimension(pnrec) :: um
      integer :: r

      if( tp.le.ptime(1) .or. pnrec.eq.1 )then
        pdisp = d(1) + dble(um(1))*(tp-ptime(1))
      elseif( tp.ge.ptime(pnrec) )then
        pdisp = d(pnrec) + dble(um(pnrec))*(tp-ptime(pnrec))
      else
        r = 1
        do while( ptime(r+1).lt.tp )
          r = r+1
        enddo
        pdisp = d(r) + (d(r+1)-d(r))*(tp-ptime(r))/(ptime(r+1)-ptime(r))
      endif

      end function pdisp

!-----------------------------------------------------------------------
!  Moving nest:  put the nest at its position at nest time t (dlx,dly =
!  its total displacement), with the parent winds relative to the
!  current umove,vmove, and re-interpolate the loaded records.

      subroutine reposition(t,dlx,dly)

      double precision, intent(in) :: t,dlx,dly
      double precision :: rx,ry
      integer :: s
      logical :: ok,cov
#ifdef MPI
      integer :: ierr
#endif

      rx = dlx - ( pdisp(t0+t,pdlx,pumr) - pdisp(t0,pdlx,pumr) )
      ry = dly - ( pdisp(t0+t,pdly,pvmr) - pdisp(t0,pdly,pvmr) )
      if( posset .and. rx.eq.curx .and. ry.eq.cury .and.        &
          umove.eq.curum .and. vmove.eq.curvm .and. ext_tver.eq.curtv ) return

      ok = .true.
      call set_weights(rx,ry,ok)
#ifdef MPI
      call MPI_ALLREDUCE(MPI_IN_PLACE,ok,1,MPI_LOGICAL,MPI_LAND,MPI_COMM_WORLD,ierr)
#endif
      if( .not. ok )then
        if(myid.eq.0)then
          print *
          print *,'  nest_read:  the moving nest has left the parent data, at nest t = ',t
          print *,'    nest, parent coords:  x = ',nest_x0+rx-ngxy*dx,' to ',nest_x0+rx+(maxx-minx)+ngxy*dx
          print *,'                          y = ',nest_y0+ry-ngxy*dy,' to ',nest_y0+ry+(maxy-miny)+ngxy*dy
          print *,'    parent data:          x = ',pxh(1),' to ',pxh(pnx)
          print *,'                          y = ',pyh(1),' to ',pyh(pny)
          if( ext_read.eq.1 )then
            print *,'    (increase ext_margin) '
          else
            print *,'    (enlarge nest_wx1..nest_wy2 in the parent run) '
          endif
          print *
        endif
        call stopcm1
      endif
      curx = rx
      cury = ry
      curum = umove
      curvm = vmove
      curtv = ext_tver
      posset = .true.

      ! loaded records:  still inside the stored regions (all processors)?
      cov = .true.
      do s=1,nslot
        if( srec(s).gt.0 ) cov = cov .and. covered(s)
      enddo
#ifdef MPI
      call MPI_ALLREDUCE(MPI_IN_PLACE,cov,1,MPI_LOGICAL,MPI_LAND,MPI_COMM_WORLD,ierr)
#endif
      do s=1,nslot
        if( srec(s).gt.0 )then
          if( cov )then
            call reinterp(s)
          else
            call load_rec(srec(s),s)
          endif
        endif
      enddo

      end subroutine reposition

!-----------------------------------------------------------------------
!  Parent index ranges (scalar points) needed by the current weights:
!  m = processor's part of the nest, w/e/s/n = boundary-face strips

      subroutine need_ranges(c,i1,i2,j1,j2)

      character(len=1), intent(in) :: c
      integer, intent(out) :: i1,i2,j1,j2

      if( c.eq.'w' .or. c.eq.'e' )then
        if( c.eq.'w' )then
          i1 = ixbw(1)
        else
          i1 = ixbe(1)
        endif
        i2 = i1
        j1 = minval(jys)
        j2 = maxval(jys)+1
      elseif( c.eq.'s' .or. c.eq.'n' )then
        if( c.eq.'s' )then
          j1 = jybs(1)
        else
          j1 = jybn(1)
        endif
        j2 = j1
        i1 = minval(ixs)
        i2 = maxval(ixs)+1
      else
        i1 = min( minval(ixs) , minval(ixu) )
        i2 = max( maxval(ixs)+1 , maxval(ixu) )
        j1 = min( minval(jys) , minval(jyv) )
        j2 = max( maxval(jys)+1 , maxval(jyv) )
      endif

      end subroutine need_ranges

      logical function covered(s)
      integer, intent(in) :: s
      covered = cov1(rgm(s),'m') .and. cov1(rgw(s),'w') .and. cov1(rge(s),'e') .and.  &
                cov1(rgs(s),'s') .and. cov1(rgn(s),'n')
      end function covered

      logical function cov1(g,c)
      type(preg), intent(in) :: g
      character(len=1), intent(in) :: c
      integer :: i1,i2,j1,j2
      call need_ranges(c,i1,i2,j1,j2)
      cov1 = ( i1.ge.g%i1 .and. i2.le.g%i2 .and. j1.ge.g%j1 .and. j2.le.g%j2 )
      end function cov1

      subroutine set_region(g,c)
      ! stored range:  the needed range plus the margin
      type(preg), intent(inout) :: g
      character(len=1), intent(in) :: c
      integer :: i1,i2,j1,j2
      call need_ranges(c,i1,i2,j1,j2)
      g%i1 = max(1,i1-pmg)
      g%i2 = min(pnx,i2+pmg)
      g%j1 = max(1,j1-pmg)
      g%j2 = min(pny,j2+pmg)
      if( allocated(g%u) ) deallocate( g%u )
      if( allocated(g%v) ) deallocate( g%v )
      if( allocated(g%w) ) deallocate( g%w )
      if( allocated(g%t) ) deallocate( g%t )
      if( allocated(g%p) ) deallocate( g%p )
      if( allocated(g%k) ) deallocate( g%k )
      if( allocated(g%q) ) deallocate( g%q )
      end subroutine set_region

!-----------------------------------------------------------------------
!  Moving nest:  interpolate the stored parent record of slot s to the
!  nest grid (current weights), winds relative to the nest

      subroutine reinterp(s)

      integer, intent(in) :: s
      integer :: n,r,i,j
      real, dimension(nk) :: zero,addu,addv

      r = srec(s)
      zero = 0.0
      addu = pumr(r) - umove
      addv = pvmr(r) - vmove

      associate( g => rgm(s) )
      call interpr(g%u,g%i1,g%i2+1,g%j1,g%j2,pnz,bu(ib,jb,1,s),ib,ie+1,jb,je,nk,ixu,wxu,jys,wys,kzs,wzs,addu)
      call interpr(g%v,g%i1,g%i2,g%j1,g%j2+1,pnz,bv(ib,jb,1,s),ib,ie,jb,je+1,nk,ixs,wxs,jyv,wyv,kzs,wzs,addv)
      call interpr(g%w,g%i1,g%i2,g%j1,g%j2,pnz+1,bw(ib,jb,1,s),ib,ie,jb,je,nk+1,ixs,wxs,jys,wys,kzw,wzw,(/zero,0.0/))
      do j=jb,je
      do i=ib,ie
        bw(i,j,1,s) = 0.0
        bw(i,j,nk+1,s) = 0.0
      enddo
      enddo
      if( tkehas )then
        call interpr(g%k,g%i1,g%i2,g%j1,g%j2,pnz+1,bk(ib,jb,1,s),ib,ie,jb,je,nk+1,ixs,wxs,jys,wys,kzw,wzw,(/zero,0.0/))
      endif
      call interpr(g%t,g%i1,g%i2,g%j1,g%j2,pnz,bt(ib,jb,1,s),ib,ie,jb,je,nk,ixs,wxs,jys,wys,kzs,wzs,dth)
      call interpr(g%p,g%i1,g%i2,g%j1,g%j2,pnz,bp(ib,jb,1,s),ib,ie,jb,je,nk,ixs,wxs,jys,wys,kzs,wzs,dpi)
      if( nterr .and. .not. ext_dem ) call sub_base(s)
      do n=1,numq
        if( qhas(n) )then
          call interpr(g%q(:,:,:,n),g%i1,g%i2,g%j1,g%j2,pnz,bq(ib,jb,1,n,s),ib,ie,jb,je,nk,ixs,wxs,jys,wys,kzs,wzs,zero)
        endif
      enddo
      end associate
      if( nterr .and. ext_dem )then
        call dem_remap(s)
        call sub_base(s)
      endif

      call interpr(rgw(s)%u,rgw(s)%i1,rgw(s)%i2+1,rgw(s)%j1,rgw(s)%j2,pnz,bnw(jb,1,s),1,1,jb,je,nk,ixbw,wxbw,jys,wys,kzs,wzs,addu)
      call interpr(rge(s)%u,rge(s)%i1,rge(s)%i2+1,rge(s)%j1,rge(s)%j2,pnz,bne(jb,1,s),1,1,jb,je,nk,ixbe,wxbe,jys,wys,kzs,wzs,addu)
      call interpr(rgs(s)%v,rgs(s)%i1,rgs(s)%i2,rgs(s)%j1,rgs(s)%j2+1,pnz,bns(ib,1,s),ib,ie,1,1,nk,ixs,wxs,jybs,wybs,kzs,wzs,addv)
      call interpr(rgn(s)%v,rgn(s)%i1,rgn(s)%i2,rgn(s)%j1,rgn(s)%j2+1,pnz,bnn(ib,1,s),ib,ie,1,1,nk,ixs,wxs,jybn,wybn,kzs,wzs,addv)

      end subroutine reinterp

!-----------------------------------------------------------------------
!  ext_terrain = 1 on a moving domain (terrmove.F):  the base state of
!  each column changes as the terrain moves through the grid;  the
!  records are re-interpolated (reposition) relative to the new one

      subroutine nest_newbase(th0,pi0)
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: th0,pi0
      integer :: i,j,k
      if( .not. allocated(th0n) ) return
      do k=1,nk
      do j=jb,je
      do i=ib,ie
        th0n(i,j,k) = th0(i,j,k)
        pi0n(i,j,k) = pi0(i,j,k)
      enddo
      enddo
      enddo
      end subroutine nest_newbase

!-----------------------------------------------------------------------
!  ext_terrain = 1:  theta', pi' of slot s from the full fields

      subroutine sub_base(s)
      integer, intent(in) :: s
      integer :: i,j,k
      do k=1,nk
      do j=jb,je
      do i=ib,ie
        bt(i,j,k,s) = bt(i,j,k,s) - th0n(i,j,k)
        bp(i,j,k,s) = bp(i,j,k,s) - pi0n(i,j,k)
      enddo
      enddo
      enddo
      end subroutine sub_base

!-----------------------------------------------------------------------
!  ext_terrain = 2:  the external data of slot s (full theta and pi),
!  interpolated level by level to CM1's points, are on the sigma levels
!  of the external terrain (ext_he);  CM1's terrain (ext_zsc:  the DEM)
!  differs inside the domain, so each column is interpolated in height
!  to CM1's levels.  Below the lowest level of the external column:
!  theta continued with the column's own gradient over its lowest 1 km
!  (between 0, well mixed, and 10 K/km), qv, u, v and the other fields
!  held.  pi:  hydrostatic on CM1's levels below the top level
!  (as process_terrain, extdata.F).  Columns on the external terrain
!  (the edges of the domain, dem_weight) are unchanged.
!-----------------------------------------------------------------------

      subroutine dem_remap(s)
      integer, intent(in) :: s
      integer :: i,j,k,n
      real :: hs,ht
      real, dimension(nk) :: zsrc,ztgt,col,thv
      real, dimension(nk+1) :: zsrcf,ztgtf,colf
      real :: dthdz
      real, parameter :: dzg = 1000.0, gmax = 0.01

      ! scalars:  theta, qv (and the hydrostatic pi), the other moisture
      ! variables;  w and tke on the w levels
      do j=jb,je
      do i=ib,ie
        hs = ext_he(i,j)
        ht = ext_zsc(i,j)
        call sfcair(i,j,dsT0(i,j,s),dsq0(i,j,s),dsp0(i,j,s))
        if( ht.eq.hs )then
          dsT1(i,j,s) = dsT0(i,j,s)
          dsq1(i,j,s) = dsq0(i,j,s)
          dsp1(i,j,s) = dsp0(i,j,s)
          cycle
        endif
        call levs(hs,ht,zsrc,ztgt,zsrcf,ztgtf)
        ! theta:  below the lowest level, the column's gradient over its
        ! lowest dzg (the gradient of the external model's lower boundary
        ! layer, mixed or stable)
        col = bt(i,j,1:nk,s)
        dthdz = max( 0.0 , min( gmax , (vint(zsrc,col,nk,zsrc(1)+dzg)-col(1))/dzg ) )
        do k=1,nk
          if( ztgt(k).lt.zsrc(1) )then
            bt(i,j,k,s) = col(1) - (zsrc(1)-ztgt(k))*dthdz
          else
            bt(i,j,k,s) = vint(zsrc,col,nk,ztgt(k))
          endif
        enddo
        do n=1,numq
          if( qhas(n) )then
            col = bq(i,j,1:nk,n,s)
            do k=1,nk
              bq(i,j,k,n,s) = max( 0.0 , vint(zsrc,col,nk,ztgt(k)) )
            enddo
          endif
        enddo
        ! pi:  at the top level from the column, hydrostatic below
        do k=1,nk
          thv(k) = bt(i,j,k,s)
          if( imoist.eq.1 .and. nqv.ge.1 )then
            if( qhas(nqv) ) thv(k) = bt(i,j,k,s)*(1.0+bq(i,j,k,nqv,s)*rv/rd)/(1.0+bq(i,j,k,nqv,s))
          endif
        enddo
        col = bp(i,j,1:nk,s)
        bp(i,j,nk,s) = col(nk) + (ztgt(nk)-zsrc(nk))*(col(nk)-col(nk-1))/(zsrc(nk)-zsrc(nk-1))
        do k=nk-1,1,-1
          bp(i,j,k,s) = bp(i,j,k+1,s) + g*(ztgt(k+1)-ztgt(k))/(cp*0.5*(thv(k)+thv(k+1)))
        enddo
        colf = bw(i,j,1:nk+1,s)
        do k=2,nk
          bw(i,j,k,s) = vint(zsrcf,colf,nk+1,ztgtf(k))
        enddo
        if( tkehas )then
          colf = bk(i,j,1:nk+1,s)
          do k=1,nk+1
            bk(i,j,k,s) = max( 0.0 , vint(zsrcf,colf,nk+1,ztgtf(k)) )
          enddo
        endif
        call sfcair(i,j,dsT1(i,j,s),dsq1(i,j,s),dsp1(i,j,s))
      enddo
      enddo

      ! u, v:  the terrain at their points is the mean of the two columns
      do j=jb,je
      do i=ib,ie+1
        hs = 0.5*(ext_he (max(ib,i-1),j)+ext_he (min(ie,i),j))
        ht = 0.5*(ext_zsc(max(ib,i-1),j)+ext_zsc(min(ie,i),j))
        if( ht.eq.hs ) cycle
        call levs(hs,ht,zsrc,ztgt,zsrcf,ztgtf)
        col = bu(i,j,1:nk,s)
        do k=1,nk
          bu(i,j,k,s) = vint(zsrc,col,nk,ztgt(k))
        enddo
      enddo
      enddo
      do j=jb,je+1
      do i=ib,ie
        hs = 0.5*(ext_he (i,max(jb,j-1))+ext_he (i,min(je,j)))
        ht = 0.5*(ext_zsc(i,max(jb,j-1))+ext_zsc(i,min(je,j)))
        if( ht.eq.hs ) cycle
        call levs(hs,ht,zsrc,ztgt,zsrcf,ztgtf)
        col = bv(i,j,1:nk,s)
        do k=1,nk
          bv(i,j,k,s) = vint(zsrc,col,nk,ztgt(k))
        enddo
      enddo
      enddo

      CONTAINS

        subroutine sfcair(i,j,t1,q1,p1)
        ! temperature, qv and pressure at the lowest level of the column
        integer, intent(in) :: i,j
        real, intent(out) :: t1,q1,p1
        t1 = bt(i,j,1,s)*bp(i,j,1,s)
        p1 = p00*bp(i,j,1,s)**cpdrd
        q1 = 0.0
        if( imoist.eq.1 .and. nqv.ge.1 )then
          if( qhas(nqv) ) q1 = bq(i,j,1,nqv,s)
        endif
        end subroutine sfcair

        subroutine levs(hs,ht,zs_,zt_,zsf,ztf)
        ! heights of the sigma levels over the ground hs and ht
        real, intent(in) :: hs,ht
        real, intent(out), dimension(nk) :: zs_,zt_
        real, intent(out), dimension(nk+1) :: zsf,ztf
        integer :: k
        do k=1,nk
          zs_(k) = hs + nsig(k)*(maxz-hs)/maxz
          zt_(k) = ht + nsig(k)*(maxz-ht)/maxz
        enddo
        do k=1,nk+1
          zsf(k) = hs + nsigf(k)*(maxz-hs)/maxz
          ztf(k) = ht + nsigf(k)*(maxz-ht)/maxz
        enddo
        end subroutine levs

        real function vint(z,a,n,zz)
        ! linear in z, the end values held outside
        integer, intent(in) :: n
        real, intent(in), dimension(n) :: z,a
        real, intent(in) :: zz
        integer :: l
        if( zz.le.z(1) )then
          vint = a(1)
        elseif( zz.ge.z(n) )then
          vint = a(n)
        else
          l = 1
          do while( z(l+1).lt.zz )
            l = l+1
          enddo
          vint = a(l) + (zz-z(l))*(a(l+1)-a(l))/(z(l+1)-z(l))
        endif
        end function vint

      end subroutine dem_remap

!-----------------------------------------------------------------------
!  As interp3, from a stored region a(ia1:ia2,ja1:ja2,n3) (parent indices)

      subroutine interpr(a,ia1,ia2,ja1,ja2,n3,b,i1,i2,j1,j2,nko,ix,wx,jy,wy,kz,wz,add)

      integer, intent(in) :: ia1,ia2,ja1,ja2,n3,i1,i2,j1,j2,nko
      real, intent(in), dimension(ia1:ia2,ja1:ja2,n3) :: a
      real, intent(out), dimension(i1:i2,j1:j2,nko) :: b
      integer, intent(in), dimension(i1:i2) :: ix
      integer, intent(in), dimension(j1:j2) :: jy
      integer, intent(in), dimension(nko) :: kz
      real, intent(in), dimension(i1:i2) :: wx
      real, intent(in), dimension(j1:j2) :: wy
      real, intent(in), dimension(nko) :: wz,add

      integer :: i,j,k,ii,jj,kk
      real :: fx,fy,fz,c0,c1

      do k=1,nko
        kk = kz(k)
        fz = wz(k)
        do j=j1,j2
          jj = jy(j)
          fy = wy(j)
          do i=i1,i2
            ii = ix(i)
            fx = wx(i)
            c0 = (1.0-fy)*((1.0-fx)*a(ii,jj  ,kk  )+fx*a(ii+1,jj  ,kk  ))   &
                +     fy *((1.0-fx)*a(ii,jj+1,kk  )+fx*a(ii+1,jj+1,kk  ))
            c1 = (1.0-fy)*((1.0-fx)*a(ii,jj  ,kk+1)+fx*a(ii+1,jj  ,kk+1))   &
                +     fy *((1.0-fx)*a(ii,jj+1,kk+1)+fx*a(ii+1,jj+1,kk+1))
            b(i,j,k) = ((1.0-fz)*c0+fz*c1)+add(k)
          enddo
        enddo
      enddo

      end subroutine interpr

!-----------------------------------------------------------------------
!  Make sure the parent records that bracket [t1,t2] (nest time) are
!  loaded.  dlx,dly:  the nest's total displacement at t1 (domainlocx,y;
!  used by a moving nest)

      subroutine nest_need(t1,t2,dlx,dly)

      double precision, intent(in) :: t1,t2,dlx,dly

      double precision :: tp1,tp2
      integer :: r,r1,r2,s
      logical :: have

      if( nest_read.ne.1 ) return

      tp1 = t0+t1
      tp2 = t0+t2

      if( tp2.gt.ptime(pnrec)+teps ) call reread_times()
      if( tp2.gt.ptime(pnrec)+teps )then
        if(myid.eq.0) print *,'  nest_read:  parent data end at t = ',ptime(pnrec),', nest needs t = ',tp2
        call stopcm1
      endif

      r1 = 0
      do r=1,pnrec
        if( ptime(r).le.tp1+teps ) r1 = r
      enddo
      if( r1.eq.0 )then
        if(myid.eq.0) print *,'  nest_read:  parent data start at t = ',ptime(1),', nest needs t = ',tp1
        call stopcm1
      endif
      r2 = r1
      do while( ptime(r2).lt.tp2-teps )
        r2 = r2+1
      enddo
      if( r2-r1+1.gt.nslot )then
        if(myid.eq.0) print *,'  nest_read:  nest time step is longer than twice the parent output interval (nest_wfrq) '
        call stopcm1
      endif

      ! free slots outside [r1,r2], then load what is missing:
      do s=1,nslot
        if( srec(s).gt.0 .and. (srec(s).lt.r1 .or. srec(s).gt.r2) ) srec(s) = 0
      enddo
      ! a moving nest:  its current position
      if( nest_moving ) call reposition(t1,dlx,dly)
      do r=r1,r2
        have = .false.
        do s=1,nslot
          if( srec(s).eq.r ) have = .true.
        enddo
        if( .not. have )then
          s = 1
          do while( srec(s).gt.0 )
            s = s+1
          enddo
          call load_rec(r,s)
        endif
      enddo

      end subroutine nest_need

!-----------------------------------------------------------------------

      subroutine reread_times()
      integer :: ncid,vid
#ifdef MPI
      integer :: ierr
#endif
#ifdef NETCDF
      if( myid.eq.0 )then
        call ncchk( nf90_open(trim(nestrfile),nf90_nowrite,ncid) )
        call getdim(ncid,'time',pnrec)
      endif
#ifdef MPI
      call MPI_BCAST(pnrec,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
#endif
      if( size(ptime).lt.pnrec )then
        deallocate( ptime )
        allocate( ptime(pnrec) )
      endif
      if( myid.eq.0 )then
        call ncchk( nf90_inq_varid(ncid,'time',vid) )
        call ncchk( nf90_get_var(ncid,vid,ptime(1:pnrec)) )
        call ncchk( nf90_close(ncid) )
      endif
#ifdef MPI
      call MPI_BCAST(ptime,pnrec,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
#endif
      call read_motion()
      call sfc_read_init()
#endif
      end subroutine reread_times

!-----------------------------------------------------------------------
!  Read parent record r, interpolate to the nest grid, store in slot s

      subroutine load_rec(r,s)

      integer, intent(in) :: r,s

      integer :: ncid,n,i,j
      real, allocatable, dimension(:,:,:) :: buf
      real, dimension(nk) :: zero

      if( nest_moving )then
        call load_rec_mov(r,s)
        return
      endif

      zero = 0.0
      if( myid.eq.0 )then
#ifdef NETCDF
        call ncchk( nf90_open(trim(nestrfile),nf90_nowrite,ncid) )
#endif
        print *,'  nest_read:  loading parent record ',r,' (t = ',ptime(r),')'
      endif

      allocate( buf(pnx+1,pny,pnz) )
      call rdbuf(ncid,'u',r,buf)
      call interp3(buf,pnx+1,pny,pnz,bu(ib,jb,1,s),ib,ie+1,jb,je,nk,ixu,wxu,jys,wys,kzs,wzs,zero)
      call interp3(buf,pnx+1,pny,pnz,bnw(jb,1,s),1,1,jb,je,nk,ixbw,wxbw,jys,wys,kzs,wzs,zero)
      call interp3(buf,pnx+1,pny,pnz,bne(jb,1,s),1,1,jb,je,nk,ixbe,wxbe,jys,wys,kzs,wzs,zero)
      deallocate( buf )

      allocate( buf(pnx,pny+1,pnz) )
      call rdbuf(ncid,'v',r,buf)
      call interp3(buf,pnx,pny+1,pnz,bv(ib,jb,1,s),ib,ie,jb,je+1,nk,ixs,wxs,jyv,wyv,kzs,wzs,zero)
      call interp3(buf,pnx,pny+1,pnz,bns(ib,1,s),ib,ie,1,1,nk,ixs,wxs,jybs,wybs,kzs,wzs,zero)
      call interp3(buf,pnx,pny+1,pnz,bnn(ib,1,s),ib,ie,1,1,nk,ixs,wxs,jybn,wybn,kzs,wzs,zero)
      deallocate( buf )

      allocate( buf(pnx,pny,pnz+1) )
      call rdbuf(ncid,'w',r,buf)
      call interp3(buf,pnx,pny,pnz+1,bw(ib,jb,1,s),ib,ie,jb,je,nk+1,ixs,wxs,jys,wys,kzw,wzw,(/zero,0.0/))
      do j=jb,je
      do i=ib,ie
        bw(i,j,1,s) = 0.0
        bw(i,j,nk+1,s) = 0.0
      enddo
      enddo
      if( tkehas )then
        call rdbuf(ncid,'tke',r,buf)
        call interp3(buf,pnx,pny,pnz+1,bk(ib,jb,1,s),ib,ie,jb,je,nk+1,ixs,wxs,jys,wys,kzw,wzw,(/zero,0.0/))
      endif
      deallocate( buf )

      allocate( buf(pnx,pny,pnz) )
      call rdbuf(ncid,'th',r,buf)
      call interp3(buf,pnx,pny,pnz,bt(ib,jb,1,s),ib,ie,jb,je,nk,ixs,wxs,jys,wys,kzs,wzs,dth)
      call rdbuf(ncid,'pi',r,buf)
      call interp3(buf,pnx,pny,pnz,bp(ib,jb,1,s),ib,ie,jb,je,nk,ixs,wxs,jys,wys,kzs,wzs,dpi)
      if( nterr .and. .not. ext_dem ) call sub_base(s)
      do n=1,numq
        if( qhas(n) )then
          call rdbuf(ncid,'q_'//trim(qnm(n)),r,buf)
          call interp3(buf,pnx,pny,pnz,bq(ib,jb,1,n,s),ib,ie,jb,je,nk,ixs,wxs,jys,wys,kzs,wzs,zero)
        endif
      enddo
      deallocate( buf )
      if( nterr .and. ext_dem )then
        call dem_remap(s)
        call sub_base(s)
      endif

#ifdef NETCDF
      if( myid.eq.0 ) call ncchk( nf90_close(ncid) )
#endif

      srec(s) = r
      stim(s) = ptime(r)

      end subroutine load_rec

!-----------------------------------------------------------------------
!  Moving nest:  read parent record r, keep the regions this processor
!  needs (plus the margin) in slot s, and interpolate it

      subroutine load_rec_mov(r,s)

      integer, intent(in) :: r,s

      integer :: ncid,n
      real, allocatable, dimension(:,:,:) :: buf

      if( myid.eq.0 )then
#ifdef NETCDF
        call ncchk( nf90_open(trim(nestrfile),nf90_nowrite,ncid) )
#endif
        print *,'  nest_read:  loading parent record ',r,' (t = ',ptime(r),') for the moving nest'
      endif

      call set_region(rgm(s),'m')
      call set_region(rgw(s),'w')
      call set_region(rge(s),'e')
      call set_region(rgs(s),'s')
      call set_region(rgn(s),'n')

      associate( g => rgm(s), gw => rgw(s), ge => rge(s), gs => rgs(s), gn => rgn(s) )

      allocate( buf(pnx+1,pny,pnz) )
      call rdbuf(ncid,'u',r,buf)
      allocate( g%u(g%i1:g%i2+1,g%j1:g%j2,pnz), gw%u(gw%i1:gw%i2+1,gw%j1:gw%j2,pnz),   &
                ge%u(ge%i1:ge%i2+1,ge%j1:ge%j2,pnz) )
      g%u = buf(g%i1:g%i2+1,g%j1:g%j2,:)
      gw%u = buf(gw%i1:gw%i2+1,gw%j1:gw%j2,:)
      ge%u = buf(ge%i1:ge%i2+1,ge%j1:ge%j2,:)
      deallocate( buf )

      allocate( buf(pnx,pny+1,pnz) )
      call rdbuf(ncid,'v',r,buf)
      allocate( g%v(g%i1:g%i2,g%j1:g%j2+1,pnz), gs%v(gs%i1:gs%i2,gs%j1:gs%j2+1,pnz),   &
                gn%v(gn%i1:gn%i2,gn%j1:gn%j2+1,pnz) )
      g%v = buf(g%i1:g%i2,g%j1:g%j2+1,:)
      gs%v = buf(gs%i1:gs%i2,gs%j1:gs%j2+1,:)
      gn%v = buf(gn%i1:gn%i2,gn%j1:gn%j2+1,:)
      deallocate( buf )

      allocate( buf(pnx,pny,pnz+1) )
      call rdbuf(ncid,'w',r,buf)
      allocate( g%w(g%i1:g%i2,g%j1:g%j2,pnz+1) )
      g%w = buf(g%i1:g%i2,g%j1:g%j2,:)
      if( tkehas )then
        call rdbuf(ncid,'tke',r,buf)
        allocate( g%k(g%i1:g%i2,g%j1:g%j2,pnz+1) )
        g%k = buf(g%i1:g%i2,g%j1:g%j2,:)
      endif
      deallocate( buf )

      allocate( buf(pnx,pny,pnz) )
      allocate( g%t(g%i1:g%i2,g%j1:g%j2,pnz), g%p(g%i1:g%i2,g%j1:g%j2,pnz),      &
                g%q(g%i1:g%i2,g%j1:g%j2,pnz,max(1,numq)) )
      call rdbuf(ncid,'th',r,buf)
      g%t = buf(g%i1:g%i2,g%j1:g%j2,:)
      call rdbuf(ncid,'pi',r,buf)
      g%p = buf(g%i1:g%i2,g%j1:g%j2,:)
      g%q = 0.0
      do n=1,numq
        if( qhas(n) )then
          call rdbuf(ncid,'q_'//trim(qnm(n)),r,buf)
          g%q(:,:,:,n) = buf(g%i1:g%i2,g%j1:g%j2,:)
        endif
      enddo
      deallocate( buf )

      end associate

#ifdef NETCDF
      if( myid.eq.0 ) call ncchk( nf90_close(ncid) )
#endif

      srec(s) = r
      stim(s) = ptime(r)
      call reinterp(s)

      end subroutine load_rec_mov

!-----------------------------------------------------------------------

      subroutine rdbuf(ncid,name,r,buf)
      integer, intent(in) :: ncid,r
      character(len=*), intent(in) :: name
      real, intent(inout), dimension(:,:,:) :: buf
      integer :: vid
#ifdef MPI
      integer :: ierr
#endif
#ifdef NETCDF
      if( myid.eq.0 )then
        call ncchk( nf90_inq_varid(ncid,name,vid) )
        call ncchk( nf90_get_var(ncid,vid,buf,start=(/1,1,1,r/),     &
                    count=(/size(buf,1),size(buf,2),size(buf,3),1/)) )
      endif
#endif
#ifdef MPI
      call MPI_BCAST(buf,size(buf),MPI_REAL,0,MPI_COMM_WORLD,ierr)
#endif
      end subroutine rdbuf

!-----------------------------------------------------------------------
!  Trilinear interpolation of a(n1,n2,n3) to b(i1:i2,j1:j2,nko), plus a
!  profile add(k).  Weights of exactly 0 or 1 copy values exactly.

      subroutine interp3(a,n1,n2,n3,b,i1,i2,j1,j2,nko,ix,wx,jy,wy,kz,wz,add)

      integer, intent(in) :: n1,n2,n3,i1,i2,j1,j2,nko
      real, intent(in), dimension(n1,n2,n3) :: a
      real, intent(out), dimension(i1:i2,j1:j2,nko) :: b
      integer, intent(in), dimension(i1:i2) :: ix
      integer, intent(in), dimension(j1:j2) :: jy
      integer, intent(in), dimension(nko) :: kz
      real, intent(in), dimension(i1:i2) :: wx
      real, intent(in), dimension(j1:j2) :: wy
      real, intent(in), dimension(nko) :: wz,add

      integer :: i,j,k,ii,jj,kk
      real :: fx,fy,fz,c0,c1

      do k=1,nko
        kk = kz(k)
        fz = wz(k)
        do j=j1,j2
          jj = jy(j)
          fy = wy(j)
          do i=i1,i2
            ii = ix(i)
            fx = wx(i)
            c0 = (1.0-fy)*((1.0-fx)*a(ii,jj  ,kk  )+fx*a(ii+1,jj  ,kk  ))   &
                +     fy *((1.0-fx)*a(ii,jj+1,kk  )+fx*a(ii+1,jj+1,kk  ))
            c1 = (1.0-fy)*((1.0-fx)*a(ii,jj  ,kk+1)+fx*a(ii+1,jj  ,kk+1))   &
                +     fy *((1.0-fx)*a(ii,jj+1,kk+1)+fx*a(ii+1,jj+1,kk+1))
            b(i,j,k) = ((1.0-fz)*c0+fz*c1)+add(k)
          enddo
        enddo
      enddo

      end subroutine interp3

!-----------------------------------------------------------------------
!  Time weights:  value = (1-a)*slot(sa) + a*slot(sb)

      subroutine tw(t,sa,sb,a)

      double precision, intent(in) :: t
      integer, intent(out) :: sa,sb
      real, intent(out) :: a

      double precision :: tp
      integer :: s

      tp = t0+t
      sa = 0
      do s=1,nslot
        if( srec(s).gt.0 .and. stim(s).le.tp+teps )then
          if( sa.eq.0 )then
            sa = s
          elseif( stim(s).gt.stim(sa) )then
            sa = s
          endif
        endif
      enddo
      if( sa.eq.0 )then
        print *,'  nest:  no parent record loaded for t = ',tp
        call stopcm1
      endif
      sb = sa
      a = 0.0
      if( tp.gt.stim(sa)+teps )then
        sb = 0
        do s=1,nslot
          if( srec(s).eq.srec(sa)+1 ) sb = s
        enddo
        if( sb.eq.0 )then
          print *,'  nest:  no parent record loaded after t = ',tp
          call stopcm1
        endif
        a = sngl( (tp-stim(sa))/(stim(sb)-stim(sa)) )
        a = max( 0.0 , min( 1.0 , a ) )
      endif

      end subroutine tw

!-----------------------------------------------------------------------
!  Is the flow leaving the nest at the boundary nearest to point (i,j)?
!  (by the parent's normal velocity on that boundary, at level k)
!  ityp:  0 = scalar (or w) point,  1 = u point,  2 = v point

      logical function outflow(i,j,k,sa,sb,a)
      integer, intent(in) :: i,j,k,sa,sb
      real, intent(in) :: a
      outflow = outfl(0,i,j,k,sa,sb,a)
      end function outflow

      logical function outfl(ityp,i,j,k,sa,sb,a)

      integer, intent(in) :: ityp,i,j,k,sa,sb
      real, intent(in) :: a
      integer :: gi,gj,ii,jj,kk
      real :: dw,de,ds,dn,dmin

      gi = myi1+i-1
      gj = myj1+j-1
      ! distance from each boundary, in grid cells
      if( ityp.eq.1 )then
        dw = real(gi-1)
        de = real(nx+1-gi)
      else
        dw = real(gi)-0.5
        de = real(nx-gi)+0.5
      endif
      if( ityp.eq.2 )then
        ds = real(gj-1)
        dn = real(ny+1-gj)
      else
        ds = real(gj)-0.5
        dn = real(ny-gj)+0.5
      endif
      ii = max(ib,min(ie,i))
      jj = max(jb,min(je,j))
      kk = max(1,min(nk,k))
      dmin = min(dw,de,ds,dn)
      if( dmin.eq.dw )then
        outfl = ( (1.0-a)*bnw(jj,kk,sa)+a*bnw(jj,kk,sb) ).lt.0.0
      elseif( dmin.eq.de )then
        outfl = ( (1.0-a)*bne(jj,kk,sa)+a*bne(jj,kk,sb) ).gt.0.0
      elseif( dmin.eq.ds )then
        outfl = ( (1.0-a)*bns(ii,kk,sa)+a*bns(ii,kk,sb) ).lt.0.0
      else
        outfl = ( (1.0-a)*bnn(ii,kk,sa)+a*bnn(ii,kk,sb) ).gt.0.0
      endif

      end function outfl

!-----------------------------------------------------------------------
!  Initial conditions from the parent (interior and ghost points)

      subroutine nest_ic(ua,va,wa,tha,ppi,qa,tkea)

      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: ua
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: va
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wa
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: tha,ppi
      real, intent(inout), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qa
      real, intent(inout), dimension(ibt:iet,jbt:jet,kbt:ket) :: tkea

      integer :: i,j,k,n,sa,sb
      real :: a

      if( nest_read.ne.1 ) return

      call nest_need(0.0d0,0.0d0,0.0d0,0.0d0)
      call tw(0.0d0,sa,sb,a)

      do k=1,nk
      do j=jb,je
      do i=ib,ie+1
        ua(i,j,k) = (1.0-a)*bu(i,j,k,sa)+a*bu(i,j,k,sb)
      enddo
      enddo
      enddo
      do k=1,nk
      do j=jb,je+1
      do i=ib,ie
        va(i,j,k) = (1.0-a)*bv(i,j,k,sa)+a*bv(i,j,k,sb)
      enddo
      enddo
      enddo
      do k=1,nk+1
      do j=jb,je
      do i=ib,ie
        wa(i,j,k) = (1.0-a)*bw(i,j,k,sa)+a*bw(i,j,k,sb)
      enddo
      enddo
      enddo
      do k=1,nk
      do j=jb,je
      do i=ib,ie
        tha(i,j,k) = (1.0-a)*bt(i,j,k,sa)+a*bt(i,j,k,sb)
        ppi(i,j,k) = (1.0-a)*bp(i,j,k,sa)+a*bp(i,j,k,sb)
      enddo
      enddo
      enddo
      if( imoist.eq.1 )then
        do n=1,numq
          if( qhas(n) )then
            do k=1,nk
            do j=jb,je
            do i=ib,ie
              qa(i,j,k,n) = (1.0-a)*bq(i,j,k,n,sa)+a*bq(i,j,k,n,sb)
            enddo
            enddo
            enddo
          endif
        enddo
      endif
      if( tkehas )then
        do k=1,nk+1
        do j=jb,je
        do i=ib,ie
          tkea(i,j,k) = (1.0-a)*bk(i,j,k,sa)+a*bk(i,j,k,sb)
        enddo
        enddo
        enddo
      endif

      if(myid.eq.0) print *,'  nest_read:  initial conditions from parent time ',t0

      end subroutine nest_ic

!-----------------------------------------------------------------------
!  Initial values of the terms that CM1 carries from one time step to
!  the next (call after getset, which resets ppx).

      subroutine nest_ic2(ppx,qpten,qtten,qvten,qcten)

      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: ppx
      real, intent(inout), dimension(ibm:iem,jbm:jem,kbm:kem) :: qpten,qtten,qvten,qcten

      integer :: r,ra,rb
      real :: a
      real, dimension(nk) :: zero

      if( nest_read.ne.1 ) return

      zero = 0.0
      ra = 0
      do r=1,pnrec
        if( ptime(r).le.t0+teps ) ra = r
      enddo
      rb = ra
      a = 0.0
      if( t0.gt.ptime(ra)+teps )then
        rb = ra+1
        a = sngl( (t0-ptime(ra))/(ptime(rb)-ptime(ra)) )
      endif

      if( ppxhas ) call icfield('ppx',ppx,ib,ie,jb,je,kb,ke,dpi)
      if( diahas )then
        call icfield('qpten',qpten,ibm,iem,jbm,jem,kbm,kem,zero)
        call icfield('qtten',qtten,ibm,iem,jbm,jem,kbm,kem,zero)
        call icfield('qvten',qvten,ibm,iem,jbm,jem,kbm,kem,zero)
        call icfield('qcten',qcten,ibm,iem,jbm,jem,kbm,kem,zero)
      endif
      if( myid.eq.0 .and. (ppxhas.or.diahas) ) print *,'  nest_read:  initial ppx/diabatic terms from parent (',ppxhas,diahas,')'

      contains

        subroutine icfield(name,f,i1,i2,j1,j2,k1,k2,add)
        character(len=*), intent(in) :: name
        integer, intent(in) :: i1,i2,j1,j2,k1,k2
        real, intent(inout), dimension(i1:i2,j1:j2,k1:k2) :: f
        real, intent(in), dimension(nk) :: add
        real, allocatable, dimension(:,:,:) :: buf,f1,f2
        integer :: ncid,i,j,k
        allocate( buf(pnx,pny,pnz), f1(ib:ie,jb:je,nk), f2(ib:ie,jb:je,nk) )
#ifdef NETCDF
        if( myid.eq.0 ) call ncchk( nf90_open(trim(nestrfile),nf90_nowrite,ncid) )
#endif
        call rdbuf(ncid,name,ra,buf)
        call interp3(buf,pnx,pny,pnz,f1,ib,ie,jb,je,nk,ixs,wxs,jys,wys,kzs,wzs,add)
        f2 = f1
        if( rb.ne.ra )then
          call rdbuf(ncid,name,rb,buf)
          call interp3(buf,pnx,pny,pnz,f2,ib,ie,jb,je,nk,ixs,wxs,jys,wys,kzs,wzs,add)
        endif
#ifdef NETCDF
        if( myid.eq.0 ) call ncchk( nf90_close(ncid) )
#endif
        do k=1,nk
        do j=max(j1,jb),min(j2,je)
        do i=max(i1,ib),min(i2,ie)
          f(i,j,k) = (1.0-a)*f1(i,j,k)+a*f2(i,j,k)
        enddo
        enddo
        enddo
        deallocate( buf, f1, f2 )
        end subroutine icfield

      end subroutine nest_ic2

!-----------------------------------------------------------------------
!  Ghost points on the lateral boundaries, from the parent at nest time t.
!  (u: also the boundary faces i=1 and i=ni+1; v: j=1 and j=nj+1)
!  At outflow points, with nest_sbc = 2, the scalar values (theta,
!  moisture, TKE) from CM1's open-boundary conditions are kept (bcs, bcw).

      subroutine nest_ghost_u(t,u)

      double precision, intent(in) :: t
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: u

      integer :: sa,sb,ilo,ihi
      real :: a

      if( nest_read.ne.1 ) return
      call tw(t,sa,sb,a)
      ilo = ib
      if( ibw.eq.1 ) ilo = 2
      ihi = ie+1
      if( ibe.eq.1 ) ihi = ni
      if( ibw.eq.1 ) call blk(ib,1,jb,je)
      if( ibe.eq.1 ) call blk(ni+1,ie+1,jb,je)
      if( ibs.eq.1 ) call blk(ilo,ihi,jb,0)
      if( ibn.eq.1 ) call blk(ilo,ihi,nj+1,je)

      contains

        subroutine blk(i1,i2,j1,j2)
        integer, intent(in) :: i1,i2,j1,j2
        integer :: i,j,k
        do k=1,nk
        do j=j1,j2
        do i=i1,i2
          u(i,j,k) = (1.0-a)*bu(i,j,k,sa)+a*bu(i,j,k,sb)
        enddo
        enddo
        enddo
        end subroutine blk

      end subroutine nest_ghost_u

      subroutine nest_ghost_v(t,v)

      double precision, intent(in) :: t
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: v

      integer :: sa,sb,ilo,ihi
      real :: a

      if( nest_read.ne.1 ) return
      call tw(t,sa,sb,a)
      ilo = ib
      if( ibw.eq.1 ) ilo = 1
      ihi = ie
      if( ibe.eq.1 ) ihi = ni
      if( ibw.eq.1 ) call blk(ib,0,jb,je+1)
      if( ibe.eq.1 ) call blk(ni+1,ie,jb,je+1)
      if( ibs.eq.1 ) call blk(ilo,ihi,jb,1)
      if( ibn.eq.1 ) call blk(ilo,ihi,nj+1,je+1)

      contains

        subroutine blk(i1,i2,j1,j2)
        integer, intent(in) :: i1,i2,j1,j2
        integer :: i,j,k
        do k=1,nk
        do j=j1,j2
        do i=i1,i2
          v(i,j,k) = (1.0-a)*bv(i,j,k,sa)+a*bv(i,j,k,sb)
        enddo
        enddo
        enddo
        end subroutine blk

      end subroutine nest_ghost_v

!  w-level fields:  ivar = nv_w (w) or nv_tke (TKE)

      subroutine nest_ghost_w(t,w,ivar)

      double precision, intent(in) :: t
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: w
      integer, intent(in) :: ivar

      integer :: sa,sb,ilo,ihi
      real :: a
      logical :: chk

      if( nest_read.ne.1 ) return
      if( ivar.eq.nv_tke .and. (.not. tkehas) ) return
      call tw(t,sa,sb,a)
      chk = ( nest_sbc.ge.2 .and. ivar.eq.nv_tke )
      ilo = ib
      if( ibw.eq.1 ) ilo = 1
      ihi = ie
      if( ibe.eq.1 ) ihi = ni
      if( ibw.eq.1 ) call blk(ib,0,jb,je)
      if( ibe.eq.1 ) call blk(ni+1,ie,jb,je)
      if( ibs.eq.1 ) call blk(ilo,ihi,jb,0)
      if( ibn.eq.1 ) call blk(ilo,ihi,nj+1,je)

      contains

        subroutine blk(i1,i2,j1,j2)
        integer, intent(in) :: i1,i2,j1,j2
        integer :: i,j,k,k1
        ! with terrain, w at the ground is CM1's (bcwsfc)
        k1 = 1
        if( nterr .and. ivar.eq.nv_w ) k1 = 2
        do k=k1,nk+1
        do j=j1,j2
        do i=i1,i2
          if( chk )then
            if( outflow(i,j,k,sa,sb,a) ) cycle
          endif
          if( ivar.eq.nv_w )then
            w(i,j,k) = (1.0-a)*bw(i,j,k,sa)+a*bw(i,j,k,sb)
          else
            w(i,j,k) = (1.0-a)*bk(i,j,k,sa)+a*bk(i,j,k,sb)
          endif
        enddo
        enddo
        enddo
        end subroutine blk

      end subroutine nest_ghost_w

!  scalars:  ivar = nv_th (theta'), nv_pi (pi'), nv_q+n (moisture variable n)

      subroutine nest_ghost_s(t,s,ivar)

      double precision, intent(in) :: t
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: s
      integer, intent(in) :: ivar

      integer :: sa,sb,ilo,ihi,n
      real :: a
      logical :: chk

      if( nest_read.ne.1 ) return
      n = 0
      if( ivar.ge.nv_q )then
        n = ivar-nv_q
        if( .not. qhas(n) ) return
      endif
      call tw(t,sa,sb,a)
      chk = ( nest_sbc.ge.2 .and. ivar.ne.nv_pi )
      ilo = ib
      if( ibw.eq.1 ) ilo = 1
      ihi = ie
      if( ibe.eq.1 ) ihi = ni
      if( ibw.eq.1 ) call blk(ib,0,jb,je)
      if( ibe.eq.1 ) call blk(ni+1,ie,jb,je)
      if( ibs.eq.1 ) call blk(ilo,ihi,jb,0)
      if( ibn.eq.1 ) call blk(ilo,ihi,nj+1,je)

      contains

        subroutine blk(i1,i2,j1,j2)
        integer, intent(in) :: i1,i2,j1,j2
        integer :: i,j,k
        do k=1,nk
        do j=j1,j2
        do i=i1,i2
          if( chk )then
            if( outflow(i,j,k,sa,sb,a) ) cycle
          endif
          if( ivar.eq.nv_th )then
            s(i,j,k) = (1.0-a)*bt(i,j,k,sa)+a*bt(i,j,k,sb)
          elseif( ivar.eq.nv_pi )then
            s(i,j,k) = (1.0-a)*bp(i,j,k,sa)+a*bp(i,j,k,sb)
          else
            s(i,j,k) = (1.0-a)*bq(i,j,k,n,sa)+a*bq(i,j,k,n,sb)
          endif
        enddo
        enddo
        enddo
        end subroutine blk

      end subroutine nest_ghost_s

!-----------------------------------------------------------------------
!  Ghost points of every prognostic array:  the "3d" arrays are set from
!  the parent, and their ghost points are copied to the "a" arrays (so
!  both are the same function of the state, including outflow points
!  with nest_sbc = 2, after a time step and after a restart).

      subroutine nest_fill_all(t,ua,va,wa,tha,ppi,qa,tkea,u3d,v3d,w3d,th3d,pp3d,q3d,tke3d)

      double precision, intent(in) :: t
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: ua,u3d
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: va,v3d
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wa,w3d
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: tha,ppi,th3d,pp3d
      real, intent(inout), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qa,q3d
      real, intent(inout), dimension(ibt:iet,jbt:jet,kbt:ket) :: tkea,tke3d

      integer :: n

      if( nest_read.ne.1 ) return
      call nest_ghost_u(t,u3d)
      call copy_ghost(u3d,ua,ib,ie+1,jb,je,kb,ke,1,0,nk)
      call nest_ghost_v(t,v3d)
      call copy_ghost(v3d,va,ib,ie,jb,je+1,kb,ke,0,1,nk)
      call nest_ghost_w(t,w3d,nv_w)
      call copy_ghost(w3d,wa,ib,ie,jb,je,kb,ke+1,0,0,nk+1)
      call nest_ghost_s(t,th3d,nv_th)
      call copy_ghost(th3d,tha,ib,ie,jb,je,kb,ke,0,0,nk)
      call nest_ghost_s(t,pp3d,nv_pi)
      call copy_ghost(pp3d,ppi,ib,ie,jb,je,kb,ke,0,0,nk)
      if( imoist.eq.1 )then
        do n=1,numq
          if( qhas(n) )then
            call nest_ghost_s(t,q3d(ibm,jbm,kbm,n),nv_q+n)
            call copy_ghost(q3d(ibm,jbm,kbm,n),qa(ibm,jbm,kbm,n),ibm,iem,jbm,jem,kbm,kem,0,0,nk)
          endif
        enddo
      endif
      if( tkehas )then
        call nest_ghost_w(t,tke3d,nv_tke)
        call copy_ghost(tke3d,tkea,ibt,iet,jbt,jet,kbt,ket,0,0,nk+1)
      endif

      end subroutine nest_fill_all

!-----------------------------------------------------------------------
!  Moving nest, after umove,vmove (or the position) changed at the end of
!  a step:  ghost points at nest time t as on a restart.  With nest_sbc = 2
!  the scalars at outflow points keep CM1's open-boundary values, so these
!  are set again first (points that changed from inflow to outflow would
!  otherwise keep the parent values of the previous fill).

      subroutine nest_refill(t,ua,va,wa,tha,ppi,qa,tkea,u3d,v3d,w3d,th3d,pp3d,q3d,tke3d)

      use bc_module, only : bcs,bcw

      double precision, intent(in) :: t
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: ua,u3d
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: va,v3d
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wa,w3d
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: tha,ppi,th3d,pp3d
      real, intent(inout), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qa,q3d
      real, intent(inout), dimension(ibt:iet,jbt:jet,kbt:ket) :: tkea,tke3d

      integer :: n

      if( nest_read.ne.1 ) return
      if( nest_sbc.ge.2 )then
        call bcs(th3d)
        if( imoist.eq.1 )then
          do n=1,numq
            if( qhas(n) ) call bcs(q3d(ibm,jbm,kbm,n))
          enddo
        endif
        if( tkehas ) call bcw(tke3d,1)
      endif
      call nest_fill_all(t,ua,va,wa,tha,ppi,qa,tkea,u3d,v3d,w3d,th3d,pp3d,q3d,tke3d)

      end subroutine nest_refill

      subroutine copy_ghost(src,dst,i1,i2,j1,j2,k1,k2,su,sv,nkv)
      ! the lateral-boundary ghost points set by nest_ghost_* (su,sv = 1
      ! for u,v staggering, which includes the boundary faces)
      integer, intent(in) :: i1,i2,j1,j2,k1,k2,su,sv,nkv
      real, intent(in),    dimension(i1:i2,j1:j2,k1:k2) :: src
      real, intent(inout), dimension(i1:i2,j1:j2,k1:k2) :: dst
      integer :: ilo,ihi
      ilo = i1
      if( ibw.eq.1 ) ilo = 1+su
      ihi = i2
      if( ibe.eq.1 ) ihi = ni
      if( ibw.eq.1 ) call cblk(i1,su,j1,j2)
      if( ibe.eq.1 ) call cblk(ni+1,i2,j1,j2)
      if( ibs.eq.1 ) call cblk(ilo,ihi,j1,sv)
      if( ibn.eq.1 ) call cblk(ilo,ihi,nj+1,j2)
      contains
        subroutine cblk(ia,ib_,ja,jb_)
        integer, intent(in) :: ia,ib_,ja,jb_
        integer :: i,j,k
        do k=1,nkv
        do j=ja,jb_
        do i=ia,ib_
          dst(i,j,k) = src(i,j,k)
        enddo
        enddo
        enddo
        end subroutine cblk
      end subroutine copy_ghost

!-----------------------------------------------------------------------
!  Normal velocity on the boundary faces (called every acoustic step).

      subroutine nest_bnd_uv(t,u3d,v3d)

      double precision, intent(in) :: t
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: v3d

      integer :: i,j,k,sa,sb
      real :: a

      if( nest_read.ne.1 ) return
      call tw(t,sa,sb,a)

      if( ibw.eq.1 )then
        do k=1,nk
        do j=1,nj
          u3d(1,j,k) = (1.0-a)*bnw(j,k,sa)+a*bnw(j,k,sb)
        enddo
        enddo
      endif
      if( ibe.eq.1 )then
        do k=1,nk
        do j=1,nj
          u3d(ni+1,j,k) = (1.0-a)*bne(j,k,sa)+a*bne(j,k,sb)
        enddo
        enddo
      endif
      if( ibs.eq.1 )then
        do k=1,nk
        do i=1,ni
          v3d(i,1,k) = (1.0-a)*bns(i,k,sa)+a*bns(i,k,sb)
        enddo
        enddo
      endif
      if( ibn.eq.1 )then
        do k=1,nk
        do i=1,ni
          v3d(i,nj+1,k) = (1.0-a)*bnn(i,k,sa)+a*bnn(i,k,sb)
        enddo
        enddo
      endif

      end subroutine nest_bnd_uv

!-----------------------------------------------------------------------
!  Relaxation toward the parent (lateral zone and nudging aloft), added
!  to the tendencies that are held fixed during the RK steps.  t is the
!  time of the state (ua,...), ie the start of the time step, so the
!  term is zero when the nest matches the parent.

      subroutine nest_relax(dt,t,ua,va,wa,tha,qa,uten1,vten1,wten1,thten1,qten)

      real, intent(in) :: dt
      double precision, intent(in) :: t
      real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua
      real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: wa
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: tha
      real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qa
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: uten1
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: vten1
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wten1
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: thten1
      real, intent(inout), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qten

      integer :: i,j,k,n,sa,sb,gf
      real :: a,rb,rt,cmax,c,cl
      logical :: chk

      if( nest_read.ne.1 ) return
      call tw(t,sa,sb,a)

      if( nest_taubdy.gt.0.0 )then
        rb = 1.0/nest_taubdy
      else
        rb = 1.0/(10.0*dt)
      endif
      rt = 0.0
      if( nest_znudge.gt.0.0 .and. nest_tautop.gt.0.0 ) rt = 1.0/nest_tautop
      cmax = 1.0/dt
      chk = ( nest_sbc.ge.2 )

      ! u, v:  boundary faces are set from the parent, so only interior faces
      ! are relaxed
      !$omp parallel do default(shared)  &
      !$omp private(i,j,k,gf,c,cl)
      do k=1,nk
      do j=1,nj
      do i=1,ni+1
        gf = myi1+i-1
        if( gf.gt.1 .and. gf.le.nx )then
          cl = rb*shu(i,j)
          c = min( cmax , max( cl , rt*shz(k) ) )
          if( c.gt.0.0 ) uten1(i,j,k) = uten1(i,j,k)-c*(ua(i,j,k)-((1.0-a)*bu(i,j,k,sa)+a*bu(i,j,k,sb)))
        endif
      enddo
      enddo
      enddo

      !$omp parallel do default(shared)  &
      !$omp private(i,j,k,gf,c,cl)
      do k=1,nk
      do j=1,nj+1
        gf = myj1+j-1
        if( gf.gt.1 .and. gf.le.ny )then
          do i=1,ni
            cl = rb*shv(i,j)
            c = min( cmax , max( cl , rt*shz(k) ) )
            if( c.gt.0.0 ) vten1(i,j,k) = vten1(i,j,k)-c*(va(i,j,k)-((1.0-a)*bv(i,j,k,sa)+a*bv(i,j,k,sb)))
          enddo
        endif
      enddo
      enddo

      !$omp parallel do default(shared)  &
      !$omp private(i,j,k,c,cl)
      do k=2,nk
      do j=1,nj
      do i=1,ni
        cl = rb*shs(i,j)
        c = min( cmax , max( cl , rt*shzw(k) ) )
        if( c.gt.0.0 ) wten1(i,j,k) = wten1(i,j,k)-c*(wa(i,j,k)-((1.0-a)*bw(i,j,k,sa)+a*bw(i,j,k,sb)))
      enddo
      enddo
      enddo

      !$omp parallel do default(shared)  &
      !$omp private(i,j,k,c,cl)
      do k=1,nk
      do j=1,nj
      do i=1,ni
        cl = rb*shs(i,j)
        if( chk .and. cl.gt.0.0 )then
          if( outflow(i,j,k,sa,sb,a) ) cl = 0.0
        endif
        c = min( cmax , max( cl , rt*shz(k) ) )
        if( c.gt.0.0 ) thten1(i,j,k) = thten1(i,j,k)-c*(tha(i,j,k)-((1.0-a)*bt(i,j,k,sa)+a*bt(i,j,k,sb)))
      enddo
      enddo
      enddo

      IF( imoist.eq.1 )THEN
        do n=1,numq
        if( qhas(n) )then
          !$omp parallel do default(shared)  &
          !$omp private(i,j,k,c,cl)
          do k=1,nk
          do j=1,nj
          do i=1,ni
            cl = rb*shs(i,j)
            if( chk .and. cl.gt.0.0 )then
              if( outflow(i,j,k,sa,sb,a) ) cl = 0.0
            endif
            c = min( cmax , max( cl , rt*shz(k) ) )
            if( c.gt.0.0 ) qten(i,j,k,n) = qten(i,j,k,n)-c*(qa(i,j,k,n)-((1.0-a)*bq(i,j,k,n,sa)+a*bq(i,j,k,n,sb)))
          enddo
          enddo
          enddo
        endif
        enddo
      ENDIF

      end subroutine nest_relax

!-----------------------------------------------------------------------

#ifdef NETCDF
      subroutine getdim(ncid,name,n)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(out) :: n
      integer :: did
      call ncchk( nf90_inq_dimid(ncid,name,did) )
      call ncchk( nf90_inquire_dimension(ncid,did,len=n) )
      end subroutine getdim

      subroutine getv(ncid,name,a)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      real, intent(inout), dimension(:) :: a
      integer :: vid
      call ncchk( nf90_inq_varid(ncid,name,vid) )
      call ncchk( nf90_get_var(ncid,vid,a) )
      end subroutine getv
#endif

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!  Surface fields of a moving domain (sfc_shift) and from the parent
!-----------------------------------------------------------------------

      subroutine sfc_shift_init(dlx,dly)
      ! shifts done so far:  the nearest whole number of cells moved
      double precision, intent(in) :: dlx,dly
      if( shinit ) return
      nshx = nint( dlx/dble(dx) )
      nshy = nint( dly/dble(dy) )
      shinit = .true.
      end subroutine sfc_shift_init

!-----------------------------------------------------------------------
!  Reader:  the surface fields in the parent file (header, and the
!  surface offsets of every record;  again when the file grows)

      subroutine sfc_read_init()

      integer :: ncid,vid,did,att,stat
      logical :: hoff
#ifdef MPI
      integer :: ierr
#endif

      hoff = .false.
#ifdef NETCDF
      if( myid.eq.0 )then
        call ncchk( nf90_open(trim(nestrfile),nf90_nowrite,ncid) )
        psfc = ( nf90_inq_varid(ncid,'sfc_tsk',vid).eq.nf90_noerr )
        if( psfc )then
          att = 0
          stat = nf90_get_att(ncid,nf90_global,'sfc_landonly',att)
          plandonly = ( att.eq.1 )
          phtsl = ( nf90_inq_varid(ncid,'sfc_tslb',vid).eq.nf90_noerr )
          pnsl = 0
          if( phtsl )then
            call ncchk( nf90_inq_dimid(ncid,'nsoil',did) )
            call ncchk( nf90_inquire_dimension(ncid,did,len=pnsl) )
          endif
          phmav = ( nf90_inq_varid(ncid,'sfc_mavail',vid).eq.nf90_noerr )
          phznt = ( nf90_inq_varid(ncid,'sfc_znt',vid).eq.nf90_noerr )
          phtab = ( nf90_inq_varid(ncid,'sfc_emiss',vid).eq.nf90_noerr )
          hoff = ( nf90_inq_varid(ncid,'sfc_offx',vid).eq.nf90_noerr )
        endif
        if( allocated(psox) ) deallocate( psox, psoy )
        allocate( psox(pnrec), psoy(pnrec) )
        psox = 0.0d0
        psoy = 0.0d0
        if( hoff )then
          call ncchk( nf90_inq_varid(ncid,'sfc_offx',vid) )
          call ncchk( nf90_get_var(ncid,vid,psox,start=(/1/),count=(/pnrec/)) )
          call ncchk( nf90_inq_varid(ncid,'sfc_offy',vid) )
          call ncchk( nf90_get_var(ncid,vid,psoy,start=(/1/),count=(/pnrec/)) )
        endif
        call ncchk( nf90_close(ncid) )
      endif
#endif
#ifdef MPI
      call MPI_BCAST(psfc     ,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(plandonly,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(phtsl    ,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(phmav    ,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(phznt    ,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(phtab    ,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(pnsl     ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      if( myid.ne.0 )then
        if( allocated(psox) ) deallocate( psox, psoy )
        allocate( psox(pnrec), psoy(pnrec) )
      endif
      call MPI_BCAST(psox,pnrec,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(psoy,pnrec,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
#endif

      end subroutine sfc_read_init

!-----------------------------------------------------------------------
!  Reader:  the surface fields of parent record r into cache entry k

      subroutine sfc_load(r,k)

      integer, intent(in) :: r,k
      integer :: ncid

      associate( c => sc(k) )
      if( .not. allocated(c%tsk) )then
        allocate( c%tsk(pnx,pny), c%tmn(pnx,pny), c%xl(pnx,pny), c%lu(pnx,pny), c%mav(pnx,pny),  &
                  c%znt(pnx,pny), c%emi(pnx,pny), c%thc(pnx,pny), c%alb(pnx,pny),               &
                  c%tsl(pnx,pny,max(1,pnsl)) )
        c%mav = 0.0
        c%znt = 0.0
        c%emi = 0.0
        c%thc = 0.0
        c%alb = 0.0
        c%tsl = 0.0
      endif
#ifdef NETCDF
      if( myid.eq.0 ) call ncchk( nf90_open(trim(nestrfile),nf90_nowrite,ncid) )
      call get2('sfc_tsk',c%tsk)
      call get2('sfc_tmn',c%tmn)
      call get2('sfc_xland',c%xl)
      call get2('sfc_lu',c%lu)
      if( phmav ) call get2('sfc_mavail',c%mav)
      if( phznt ) call get2('sfc_znt',c%znt)
      if( phtab )then
        call get2('sfc_emiss',c%emi)
        call get2('sfc_thc',c%thc)
        call get2('sfc_albd',c%alb)
      endif
      if( phtsl )then
        if( myid.eq.0 ) call ncchk( nf90_get_var(ncid,vidof('sfc_tslb'),c%tsl,start=(/1,1,1,r/),count=(/pnx,pny,pnsl,1/)) )
        call bc2(c%tsl,pnx*pny*pnsl)
      endif
      if( myid.eq.0 ) call ncchk( nf90_close(ncid) )
#endif
      c%r = r
      end associate

      contains

        subroutine get2(name,f)
        character(len=*), intent(in) :: name
        real, intent(inout), dimension(pnx,pny) :: f
#ifdef NETCDF
        if( myid.eq.0 ) call ncchk( nf90_get_var(ncid,vidof(name),f,start=(/1,1,r/),count=(/pnx,pny,1/)) )
#endif
        call bc2(f,pnx*pny)
        end subroutine get2

        integer function vidof(name)
        character(len=*), intent(in) :: name
#ifdef NETCDF
        call ncchk( nf90_inq_varid(ncid,name,vidof) )
#endif
        end function vidof

        subroutine bc2(f,n)
        integer, intent(in) :: n
        real, intent(inout), dimension(n) :: f
#ifdef MPI
        integer :: ierr
        call MPI_BCAST(f,n,MPI_REAL,0,MPI_COMM_WORLD,ierr)
#endif
        end subroutine bc2

      end subroutine sfc_load

!-----------------------------------------------------------------------
!  Reader:  the parent records around nest time t (all processors)

      subroutine sfc_prepare(t,r1,r2,k1,k2,a)

      double precision, intent(in) :: t
      integer, intent(out) :: r1,r2,k1,k2
      real, intent(out) :: a
      double precision :: tp
      integer :: r

      tp = t0+t
      if( tp.gt.ptime(pnrec)+teps ) call reread_times()
      r1 = 1
      do r=1,pnrec
        if( ptime(r).le.tp+teps ) r1 = r
      enddo
      r2 = min(r1+1,pnrec)
      a = 0.0
      if( r2.gt.r1 ) a = real( max(0.0d0,min(1.0d0,(tp-ptime(r1))/(ptime(r2)-ptime(r1)))) )
      call need(r1,r2,k1)
      call need(r2,r1,k2)

      contains

        subroutine need(r,other,k)
        integer, intent(in) :: r,other
        integer, intent(out) :: k
        if( sc(1)%r.eq.r )then
          k = 1
        elseif( sc(2)%r.eq.r )then
          k = 2
        else
          k = 1
          if( sc(1)%r.eq.other ) k = 2
          call sfc_load(r,k)
        endif
        end subroutine need

      end subroutine sfc_prepare

!-----------------------------------------------------------------------
!  Surface fields at the points (ic(m),jc(m)), m=1,n, from the parent at
!  nest time t (the ground under the points, given the shifts nshx,nshy).
!  Collective (all processors call it, n may be 0).

      subroutine sfc_fill(t,n,ic,jc,nsl,tsk,tmn,tslb,xland,lu_index,mavail,znt,emiss,thc,albd)

      use init_surface_module, only : getlanduse

      double precision, intent(in) :: t
      integer, intent(in) :: n,nsl
      integer, intent(in), dimension(max(1,n)) :: ic,jc
      real, intent(inout), dimension(ib:ie,jb:je) :: tsk,xland,znt,tmn,mavail,emiss,thc,albd
      real, intent(inout), dimension(ib:ie,jb:je,nsl) :: tslb
      integer, intent(inout), dimension(ib:ie,jb:je) :: lu_index

      integer :: r1,r2,k1,k2,kc,m,i,j,l,ii,jj,in,jn
      real :: a,wi,wj
      double precision :: gx,gy,dp0x,dp0y
      real, dimension(max(1,n)) :: vtsk,vtmn,vxl,vlu,vmav,vznt,vemi,vthc,valb
      real, dimension(max(1,n),max(1,pnsl)) :: vtsl
      integer, dimension(max(1,n),1) :: tlu
      real, dimension(max(1,n),1) :: txl,tem,tth,tal,tzn,tmv
      real, dimension(nsl) :: zsl
      logical :: land

      call sfc_prepare(t,r1,r2,k1,k2,a)
      kc = k1
      if( a.ge.0.5 ) kc = k2
      dp0x = pdisp(t0,pdlx,pumr)
      dp0y = pdisp(t0,pdly,pvmr)

      do m=1,n
        i = ic(m)
        j = jc(m)
        ! the ground under point (i,j):  parent coordinates plus the
        ! parent's displacement
        gx = dble(nest_x0)+(dble(cxh(i))-xorg)+dble(dx)*dble(nshx)+dp0x
        gy = dble(nest_y0)+(dble(cyh(j))-yorg)+dble(dy)*dble(nshy)+dp0y
        vtsk(m) = 0.0
        vtmn(m) = 0.0
        vmav(m) = 0.0
        vznt(m) = 0.0
        vtsl(m,:) = 0.0
        call smp(k1,r1,1.0-a)
        if( r2.ne.r1 ) call smp(k2,r2,a)
      enddo

      ! land-use table (season):  for external data, and for files without
      ! emissivity etc.
      if( plandonly .or. (.not. phtab) )then
        do m=1,n
          tlu(m,1) = nint(vlu(m))
          if( vxl(m).gt.1.5 ) tlu(m,1) = 16
        enddo
        call getlanduse(season,myid,1,n,1,1,1,n,1,1,tlu,txl,tem,tth,tal,tzn,tmv)
      endif

      ! CM1 slab levels (as in init_surface)
      zsl(1) = 0.005
      do l=2,nsl
        zsl(l) = zsl(l-1) + 0.005*(2.0**(l-2)) + 0.005*(2.0**(l-1))
      enddo

      do m=1,n
        i = ic(m)
        j = jc(m)
        tsk(i,j) = vtsk(m)
        IF( plandonly )THEN
          ! external data (as ext_sfc_land, getlanduse, ext_sfc_soil)
          lu_index(i,j) = tlu(m,1)
          xland(i,j) = txl(m,1)
          emiss(i,j) = tem(m,1)
          thc(i,j) = tth(m,1)
          albd(i,j) = tal(m,1)
          znt(i,j) = tzn(m,1)
          mavail(i,j) = tmv(m,1)
          land = ( xland(i,j).lt.1.5 )
          if( land )then
            if( phmav ) mavail(i,j) = max(0.0,min(1.0,vmav(m)))
            if( phznt ) znt(i,j) = max(1.0e-5,vznt(m))
            tmn(i,j) = vtmn(m)
          else
            tmn(i,j) = tsk(i,j)
          endif
          if( land .and. phtsl .and. pnsl.eq.nsl )then
            do l=1,nsl
              tslb(i,j,l) = vtsl(m,l)
            enddo
          else
            call linprof()
          endif
        ELSE
          ! a CM1 parent
          tmn(i,j) = vtmn(m)
          xland(i,j) = vxl(m)
          lu_index(i,j) = nint(vlu(m))
          if( phmav ) mavail(i,j) = vmav(m)
          if( phznt ) znt(i,j) = vznt(m)
          if( phtab )then
            emiss(i,j) = vemi(m)
            thc(i,j) = vthc(m)
            albd(i,j) = valb(m)
          else
            emiss(i,j) = tem(m,1)
            thc(i,j) = tth(m,1)
            albd(i,j) = tal(m,1)
            if( .not. phmav ) mavail(i,j) = tmv(m,1)
            if( .not. phznt ) znt(i,j) = tzn(m,1)
          endif
          if( phtsl .and. pnsl.eq.nsl )then
            do l=1,nsl
              tslb(i,j,l) = vtsl(m,l)
            enddo
          else
            call linprof()
          endif
        ENDIF
      enddo

      contains

        subroutine smp(k,r,wt)
        ! add record r (cache entry k) with weight wt;  the categorical
        ! fields from the record nearest in time (kc)
        integer, intent(in) :: k,r
        real, intent(in) :: wt
        call locate(pxh,pnx,gx-psox(r),ii,wi)
        call locate(pyh,pny,gy-psoy(r),jj,wj)
        in = ii
        if( wi.ge.0.5 ) in = ii+1
        jn = jj
        if( wj.ge.0.5 ) jn = jj+1
        associate( c => sc(k) )
        vtsk(m) = vtsk(m) + wt*bl(c%tsk)
        vtmn(m) = vtmn(m) + wt*bl(c%tmn)
        if( phmav ) vmav(m) = vmav(m) + wt*bl(c%mav)
        if( phznt ) vznt(m) = vznt(m) + wt*bl(c%znt)
        if( phtsl )then
          do l=1,pnsl
            vtsl(m,l) = vtsl(m,l) + wt*bl(c%tsl(:,:,l))
          enddo
        endif
        if( k.eq.kc )then
          vxl(m) = c%xl(in,jn)
          vlu(m) = c%lu(in,jn)
          vemi(m) = c%emi(in,jn)
          vthc(m) = c%thc(in,jn)
          valb(m) = c%alb(in,jn)
        endif
        end associate
        end subroutine smp

        real function bl(f)
        real, intent(in), dimension(pnx,pny) :: f
        bl = (1.0-wj)*((1.0-wi)*f(ii,jj  )+wi*f(ii+1,jj  ))   &
            +     wj *((1.0-wi)*f(ii,jj+1)+wi*f(ii+1,jj+1))
        end function bl

        subroutine linprof()
        ! soil profile between the skin and deep temperatures (init_surface)
        do l=1,nsl
          tslb(i,j,l) = ( tsk(i,j)*(zsl(nsl)-zsl(l)) + tmn(i,j)*(zsl(l)-zsl(1)) )/(zsl(nsl)-zsl(1))
        enddo
        end subroutine linprof

      end subroutine sfc_fill

      subroutine locate(p,np,x,i,w)
      ! p(i) <= x <= p(i+1), w = weight of p(i+1);  clamped at the ends
      integer, intent(in) :: np
      real, intent(in), dimension(np) :: p
      double precision, intent(in) :: x
      integer, intent(out) :: i
      real, intent(out) :: w
      integer :: lo,hi,mid
      if( x.le.dble(p(1)) )then
        i = 1
        w = 0.0
      elseif( x.ge.dble(p(np)) )then
        i = np-1
        w = 1.0
      else
        lo = 1
        hi = np
        do while( hi-lo.gt.1 )
          mid = (lo+hi)/2
          if( dble(p(mid)).le.x )then
            lo = mid
          else
            hi = mid
          endif
        enddo
        i = lo
        w = real( (x-dble(p(i)))/(dble(p(i+1))-dble(p(i))) )
      endif
      end subroutine locate

!-----------------------------------------------------------------------
!  Nest (nest_sfc = 1):  initial surface fields from the parent

      subroutine nest_sfc_ic(nsl,tsk,tmn,tslb,xland,lu_index,mavail,znt,emiss,thc,albd)

      integer, intent(in) :: nsl
      real, intent(inout), dimension(ib:ie,jb:je) :: tsk,xland,znt,tmn,mavail,emiss,thc,albd
      real, intent(inout), dimension(ib:ie,jb:je,nsl) :: tslb
      integer, intent(inout), dimension(ib:ie,jb:je) :: lu_index

      integer :: n,i,j
      integer, allocatable, dimension(:) :: ic,jc

      if( nest_read.ne.1 .or. ext_read.eq.1 .or. nest_sfc.ne.1 .or. sfcmodel.lt.1 ) return
      if( .not. psfc )then
        if(myid.eq.0) print *,'  nest_read:  no surface fields in the parent data;  the nest sets its own (nest_sfc) '
        return
      endif
      allocate( ic((ie-ib+1)*(je-jb+1)), jc((ie-ib+1)*(je-jb+1)) )
      n = 0
      do j=jb,je
      do i=ib,ie
        n = n+1
        ic(n) = i
        jc(n) = j
      enddo
      enddo
      nshx = 0
      nshy = 0
      call sfc_fill(0.0d0,n,ic,jc,nsl,tsk,tmn,tslb,xland,lu_index,mavail,znt,emiss,thc,albd)
      deallocate( ic, jc )
      if(myid.eq.0) print *,'  nest_read:  initial surface fields from the parent (nest_sfc = 1) '

      end subroutine nest_sfc_ic

!-----------------------------------------------------------------------
!  ext_terrain = 2, ext_dem_sfcadj = 1 (new runs, after nest_ic):  the
!  skin and soil temperatures come from the external model at its own
!  ground height (ext_sfc_land, ext_sfc_soil);  where CM1's ground (the
!  DEM) is at another height, shift them on land by the change of the air
!  temperature at the lowest level that dem_remap made,
!
!      dT = T(CM1's column) - T(external column),
!
!  so the skin - air difference, and so the sensible heat flux, is the
!  external model's.  The moisture availability is scaled so that
!  mavail*(qsat(tsk) - qv) is unchanged too (the latent heat flux), where
!  both differences are positive (evaporation).  Columns on the external
!  terrain (the edges) are unchanged.  On a moving domain the cells that
!  enter are on the external terrain (dem_weight = 0), so nest_sfc_move
!  needs no shift.
!-----------------------------------------------------------------------

      subroutine dem_sfc_ic(nsl,tsk,tmn,tslb,xland,mavail)

      integer, intent(in) :: nsl
      real, intent(inout), dimension(ib:ie,jb:je) :: tsk,tmn,xland,mavail
      real, intent(inout), dimension(ib:ie,jb:je,nsl) :: tslb

      integer :: i,j,l,sa,sb
      real :: a,dT,t0,q0,p0,t1,q1,p1,dq0,dq1,dmax

      if( nest_read.ne.1 .or. .not. nterr .or. .not. ext_dem .or. ext_dem_sfcadj.ne.1  &
          .or. sfcmodel.lt.1 ) return

      call tw(0.0d0,sa,sb,a)
      dmax = 0.0
      do j=jb,je
      do i=ib,ie
        if( xland(i,j).gt.1.5 ) cycle
        if( ext_zsc(i,j).eq.ext_he(i,j) ) cycle
        t0 = (1.0-a)*dsT0(i,j,sa)+a*dsT0(i,j,sb)
        t1 = (1.0-a)*dsT1(i,j,sa)+a*dsT1(i,j,sb)
        q0 = (1.0-a)*dsq0(i,j,sa)+a*dsq0(i,j,sb)
        q1 = (1.0-a)*dsq1(i,j,sa)+a*dsq1(i,j,sb)
        p0 = (1.0-a)*dsp0(i,j,sa)+a*dsp0(i,j,sb)
        p1 = (1.0-a)*dsp1(i,j,sa)+a*dsp1(i,j,sb)
        dT = t1 - t0
        dq0 = qsat(tsk(i,j),p0) - q0
        dq1 = qsat(tsk(i,j)+dT,p1) - q1
        tsk(i,j) = tsk(i,j) + dT
        tmn(i,j) = tmn(i,j) + dT
        do l=1,nsl
          tslb(i,j,l) = tslb(i,j,l) + dT
        enddo
        if( dq0.gt.1.0e-4 .and. dq1.gt.1.0e-4 )  &
          mavail(i,j) = max( 0.0 , min( 1.0 , mavail(i,j)*dq0/dq1 ) )
        if( i.ge.1 .and. i.le.ni .and. j.ge.1 .and. j.le.nj ) dmax = max( dmax , abs(dT) )
      enddo
      enddo
      if( myid.eq.0 ) print *,'  ext_dem_sfcadj:  skin and soil temperatures shifted for the DEM (max |dT| on processor 0:',dmax,' K)'

      contains

        real function qsat(t,p)
        real, intent(in) :: t,p
        real :: es
        es = 611.2*exp(17.67*(t-273.15)/(t-29.65))
        qsat = eps*es/max(p-es,1.0)
        end function qsat

      end subroutine dem_sfc_ic

!-----------------------------------------------------------------------
!  Moving domain (sfc_shift):  at the end of a time step, shift the
!  surface fields by whole cells when the domain has moved to the next
!  cell (nearest whole number of cells moved since t=0), and fill the
!  uncovered row/column from the parent or external data (else from the
!  neighbouring cell).  Collective.

      subroutine nest_sfc_move(t,dlx,dly,nsl,tsk,tmn,tslb,xland,lu_index,mavail,znt,emiss,thc,albd, &
                               ust,qsfc,hfx,qfx,tml,t0ml,hml,h0ml,huml,hvml)

      double precision, intent(in) :: t,dlx,dly
      integer, intent(in) :: nsl
      real, intent(inout), dimension(ib:ie,jb:je) :: tsk,xland,znt,ust,tmn,mavail,emiss,thc,albd,  &
                                                     qsfc,hfx,qfx
      real, intent(inout), dimension(ib:ie,jb:je,nsl) :: tslb
      integer, intent(inout), dimension(ib:ie,jb:je) :: lu_index
      real, intent(inout), dimension(ibl:iel,jbl:jel) :: tml,t0ml,hml,h0ml,huml,hvml

      integer :: tx,ty,sx,sy,n,i,j,l
      logical :: src
      real, allocatable, dimension(:,:) :: rlu
      integer, allocatable, dimension(:) :: ic,jc

      if( .not. sfc_shift ) return
      call sfc_shift_init(dlx,dly)
      tx = nint( dlx/dble(dx) )
      ty = nint( dly/dble(dy) )
      if( tx.eq.nshx .and. ty.eq.nshy ) return

      src = psfc .and. ( ext_read.eq.1 .or. nest_sfc.eq.1 )
      allocate( rlu(ib:ie,jb:je), ic(max(ni,nj)), jc(max(ni,nj)) )

      do while( tx.ne.nshx .or. ty.ne.nshy )
        sx = 0
        sy = 0
        if( tx.ne.nshx )then
          sx = sign(1,tx-nshx)
        else
          sy = sign(1,ty-nshy)
        endif
        call shift_all(sx,sy)
        nshx = nshx+sx
        nshy = nshy+sy
        ! the uncovered column/row (processors at that boundary)
        n = 0
        if( sx.eq.1 .and. ibe.eq.1 ) call col(ni)
        if( sx.eq.-1 .and. ibw.eq.1 ) call col(1)
        if( sy.eq.1 .and. ibn.eq.1 ) call row(nj)
        if( sy.eq.-1 .and. ibs.eq.1 ) call row(1)
        if( src ) call sfc_fill(t,n,ic,jc,nsl,tsk,tmn,tslb,xland,lu_index,mavail,znt,emiss,thc,albd)
      enddo

      ! halo points from the neighbouring processors
      call exch2(tsk)
      call exch2(xland)
      call exch2(znt)
      call exch2(ust)
      call exch2(tmn)
      call exch2(mavail)
      call exch2(emiss)
      call exch2(thc)
      call exch2(albd)
      call exch2(qsfc)
      call exch2(hfx)
      call exch2(qfx)
      do l=1,nsl
        call exch2(tslb(ib,jb,l))
      enddo
      rlu = real(lu_index)
      call exch2(rlu)
      lu_index = nint(rlu)
      if( oceanmodel.eq.2 )then
        call exch2(tml)
        call exch2(t0ml)
        call exch2(hml)
        call exch2(h0ml)
        call exch2(huml)
        call exch2(hvml)
      endif

      deallocate( rlu, ic, jc )

      contains

        subroutine col(i0)
        integer, intent(in) :: i0
        do j=1,nj
          n = n+1
          ic(n) = i0
          jc(n) = j
        enddo
        end subroutine col

        subroutine row(j0)
        integer, intent(in) :: j0
        do i=1,ni
          n = n+1
          ic(n) = i
          jc(n) = j0
        enddo
        end subroutine row

        subroutine shift_all(sx,sy)
        integer, intent(in) :: sx,sy
        call shift2(tsk,sx,sy)
        call shift2(xland,sx,sy)
        call shift2(znt,sx,sy)
        call shift2(ust,sx,sy)
        call shift2(tmn,sx,sy)
        call shift2(mavail,sx,sy)
        call shift2(emiss,sx,sy)
        call shift2(thc,sx,sy)
        call shift2(albd,sx,sy)
        call shift2(qsfc,sx,sy)
        call shift2(hfx,sx,sy)
        call shift2(qfx,sx,sy)
        do l=1,nsl
          call shift2(tslb(ib,jb,l),sx,sy)
        enddo
        rlu = real(lu_index)
        call shift2(rlu,sx,sy)
        lu_index = nint(rlu)
        if( oceanmodel.eq.2 )then
          call shift2(tml,sx,sy)
          call shift2(t0ml,sx,sy)
          call shift2(hml,sx,sy)
          call shift2(h0ml,sx,sy)
          call shift2(huml,sx,sy)
          call shift2(hvml,sx,sy)
        endif
        end subroutine shift_all

      end subroutine nest_sfc_move

!-----------------------------------------------------------------------
!  Shift a surface field by one cell:  sx = 1, a(i) = a(i+1) (the domain
!  moved +x over the ground);  at an outer boundary the edge value is
!  kept (sfc_fill may set it)

      subroutine shift2(a,sx,sy)

      real, intent(inout), dimension(ib:ie,jb:je) :: a
      integer, intent(in) :: sx,sy
      integer :: i,j,i2,j2

      call exch2(a)
      i2 = ni
      if( ibe.eq.1 ) i2 = ni-1
      j2 = nj
      if( ibn.eq.1 ) j2 = nj-1
      if( sx.eq.1 )then
        do j=1,nj
        do i=1,i2
          a(i,j) = a(i+1,j)
        enddo
        enddo
      elseif( sx.eq.-1 )then
        do j=1,nj
          do i=ni,2,-1
            a(i,j) = a(i-1,j)
          enddo
          if( ibw.ne.1 ) a(1,j) = a(0,j)
        enddo
      elseif( sy.eq.1 )then
        do j=1,j2
        do i=1,ni
          a(i,j) = a(i,j+1)
        enddo
        enddo
      elseif( sy.eq.-1 )then
        do j=nj,2,-1
        do i=1,ni
          a(i,j) = a(i,j-1)
        enddo
        enddo
        if( ibs.ne.1 )then
          do i=1,ni
            a(i,1) = a(i,0)
          enddo
        endif
      endif

      end subroutine shift2

!-----------------------------------------------------------------------
!  Halo points (ngxy wide) of a 2d field from the neighbouring processors
!  (outer boundaries:  unchanged)

      subroutine exch2(a)

      real, intent(inout), dimension(ib:ie,jb:je) :: a
#ifdef MPI
      integer :: w,e,s,n,ierr,ne,nn
      real, allocatable, dimension(:) :: sb,rb

      w = mywest
      e = myeast
      s = mysouth
      n = mynorth
      if( ibw.eq.1 ) w = MPI_PROC_NULL
      if( ibe.eq.1 ) e = MPI_PROC_NULL
      if( ibs.eq.1 ) s = MPI_PROC_NULL
      if( ibn.eq.1 ) n = MPI_PROC_NULL

      ne = ngxy*nj
      allocate( sb(ne), rb(ne) )
      sb = reshape( a(1:ngxy,1:nj) , (/ne/) )
      call MPI_SENDRECV(sb,ne,MPI_REAL,w,401,rb,ne,MPI_REAL,e,401,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      if( e.ne.MPI_PROC_NULL ) a(ni+1:ni+ngxy,1:nj) = reshape( rb , (/ngxy,nj/) )
      sb = reshape( a(ni-ngxy+1:ni,1:nj) , (/ne/) )
      call MPI_SENDRECV(sb,ne,MPI_REAL,e,402,rb,ne,MPI_REAL,w,402,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      if( w.ne.MPI_PROC_NULL ) a(1-ngxy:0,1:nj) = reshape( rb , (/ngxy,nj/) )
      deallocate( sb, rb )

      nn = (ie-ib+1)*ngxy
      allocate( sb(nn), rb(nn) )
      sb = reshape( a(ib:ie,1:ngxy) , (/nn/) )
      call MPI_SENDRECV(sb,nn,MPI_REAL,s,403,rb,nn,MPI_REAL,n,403,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      if( n.ne.MPI_PROC_NULL ) a(ib:ie,nj+1:nj+ngxy) = reshape( rb , (/ie-ib+1,ngxy/) )
      sb = reshape( a(ib:ie,nj-ngxy+1:nj) , (/nn/) )
      call MPI_SENDRECV(sb,nn,MPI_REAL,n,404,rb,nn,MPI_REAL,s,404,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      if( s.ne.MPI_PROC_NULL ) a(ib:ie,1-ngxy:0) = reshape( rb , (/ie-ib+1,ngxy/) )
      deallocate( sb, rb )
#endif

      end subroutine exch2

  END MODULE nest_module

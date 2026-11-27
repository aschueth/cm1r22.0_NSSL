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
  !-----------------------------------------------------------------------

#ifdef MPI
  use mpi
#endif
#ifdef NETCDF
  use netcdf
#endif
  use input
  use constants, only : cp,p00,rd,rv,cpdrd,rddcv
  implicit none

  private
  public :: nest_write_step, nest_read_init, nest_ic, nest_ic2, nest_need,  &
            nest_fill_all, nest_ghost_u, nest_ghost_v, nest_ghost_w,  &
            nest_ghost_s, nest_bnd_uv, nest_relax

  integer, parameter, public :: nv_w = 1, nv_tke = 2, nv_th = 3, nv_pi = 4, nv_q = 10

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
  real    :: wxbw(1),wxbe(1),wybs(1),wybn(1)
  integer, dimension(nslot) :: srec
  double precision, dimension(nslot) :: stim
  real, allocatable, dimension(:,:,:,:) :: bu,bv,bw,bt,bp,bk
  real, allocatable, dimension(:,:,:,:,:) :: bq
  real, allocatable, dimension(:,:,:) :: bnw,bne,bns,bnn
  real, allocatable, dimension(:,:) :: shs,shu,shv
  real, allocatable, dimension(:) :: shz,shzw

  CONTAINS

!-----------------------------------------------------------------------
!  Parent:  write a record every nest_wfrq seconds
!-----------------------------------------------------------------------

      subroutine nest_write_step(mtime,restarted,xhref,xfref,yhref,yfref,zh,zf,th0,pi0,qname, &
                                 ua,va,wa,tha,ppi,qa,tkea,ppx,qpten,qtten,qvten,qcten)

      double precision, intent(in) :: mtime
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

      if( .not. wready )then
        call wsetup(mtime,restarted,xhref,xfref,yhref,yfref,zh,zf,th0,pi0,qname)
        wready = .true.
      endif

      if( mtime.lt.(nestwtim-teps) ) return

      call wrecord(mtime,qname,ua,va,wa,tha,ppi,qa,tkea,ppx,qpten,qtten,qvten,qcten)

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

      integer :: ncid,dt_,dxs,dxu,dys,dyv,dzs,dzw,n,k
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

      call ncchk( nf90_put_att(ncid,nf90_global,'cm1_nest_version',1) )
      call ncchk( nf90_put_att(ncid,nf90_global,'nx_parent',nx) )
      call ncchk( nf90_put_att(ncid,nf90_global,'ny_parent',ny) )
      call ncchk( nf90_put_att(ncid,nf90_global,'i1_parent',gi1) )
      call ncchk( nf90_put_att(ncid,nf90_global,'j1_parent',gj1) )
      call ncchk( nf90_put_att(ncid,nf90_global,'umove',umove) )
      call ncchk( nf90_put_att(ncid,nf90_global,'vmove',vmove) )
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

      subroutine wrecord(mtime,qname,ua,va,wa,tha,ppi,qa,tkea,ppx,qpten,qtten,qvten,qcten)

      double precision, intent(in) :: mtime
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

      wrec = wrec+1

#ifdef NETCDF
      if( myid.eq.0 )then
        call ncchk( nf90_open(nestfile,nf90_write,ncid) )
        call ncchk( nf90_inq_varid(ncid,'time',vid) )
        call ncchk( nf90_put_var(ncid,vid,(/mtime/),start=(/wrec/),count=(/1/)) )
        print *,'  nest_write:  record ',wrec,' at t = ',mtime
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

      subroutine gath(a,ia1,ia2,ja1,ja2,ka1,ka2,su,sv,nkv,buf,ncid,name)

      integer, intent(in) :: ia1,ia2,ja1,ja2,ka1,ka2,su,sv,nkv,ncid
      real, intent(in), dimension(ia1:ia2,ja1:ja2,ka1:ka2) :: a
      real, intent(inout), dimension(wnx+su,wny+sv,nkv) :: buf
      character(len=*), intent(in) :: name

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
        call ncchk( nf90_put_var(ncid,vid,buf,start=(/1,1,1,wrec/),count=(/wnx+su,wny+sv,nkv,1/)) )
      endif
#endif

      end subroutine gath

!-----------------------------------------------------------------------
!  Nest:  read the file header, set up interpolation and relaxation
!-----------------------------------------------------------------------

      subroutine nest_read_init(dt,xh,xf,yh,yf,xfref,yfref,zh,zf,th0,pi0,qname)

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

      integer :: i,j,k,n,ncid,vid,gi,gj,nr,kn
      real :: pum,pvm,pzt,distx,disty,maxdth,maxdpi,zr,thr,pir,wn
      real, dimension(nk) :: zcol
      double precision :: xorg,yorg,x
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
        call ncchk( nf90_get_att(ncid,nf90_global,'ztop',pzt) )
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
      call MPI_BCAST(pzt  ,1,MPI_REAL,0,MPI_COMM_WORLD,ierr)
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
      if( abs(pum-umove).gt.1.0e-4 .or. abs(pvm-vmove).gt.1.0e-4 )then
        if(myid.eq.0) print *,'  nest_read:  umove,vmove must match the parent run: ',umove,vmove,' vs ',pum,pvm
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

      ok = .true.
      do i=ib,ie
        x = dble(nest_x0)+(dble(xh(i))-xorg)
        call findw(pnx,pxh,x,ixs(i),wxs(i),ok)
      enddo
      do i=ib,ie+1
        x = dble(nest_x0)+(dble(xf(i))-xorg)
        call findw(pnx+1,pxf,x,ixu(i),wxu(i),ok)
      enddo
      do j=jb,je
        x = dble(nest_y0)+(dble(yh(j))-yorg)
        call findw(pny,pyh,x,jys(j),wys(j),ok)
      enddo
      do j=jb,je+1
        x = dble(nest_y0)+(dble(yf(j))-yorg)
        call findw(pny+1,pyf,x,jyv(j),wyv(j),ok)
      enddo
      ! boundary faces:
      call findw(pnx+1,pxf,dble(nest_x0)+(dble(xfref(1))-xorg),ixbw(1),wxbw(1),ok)
      call findw(pnx+1,pxf,dble(nest_x0)+(dble(xfref(nx+1))-xorg),ixbe(1),wxbe(1),ok)
      call findw(pny+1,pyf,dble(nest_y0)+(dble(yfref(1))-yorg),jybs(1),wybs(1),ok)
      call findw(pny+1,pyf,dble(nest_y0)+(dble(yfref(ny+1))-yorg),jybn(1),wybn(1),ok)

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

      ! vertical (clamped at the ends):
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

      !---------------------------------------------
      ! storage for parent records on the nest grid

      allocate( bu(ib:ie+1,jb:je,nk,nslot), bv(ib:ie,jb:je+1,nk,nslot) )
      allocate( bw(ib:ie,jb:je,nk+1,nslot), bt(ib:ie,jb:je,nk,nslot), bp(ib:ie,jb:je,nk,nslot) )
      allocate( bq(ib:ie,jb:je,nk,max(1,numq),nslot) )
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
        print *,'    relaxation zone = ',nr,' cells,  nest_taubdy = ',nest_taubdy,'  nest_sbc = ',nest_sbc
        if( nest_znudge.gt.0.0 ) print *,'    nudging above z = ',nest_znudge,' (ramp ',nest_dznudge,' m), nest_tautop = ',nest_tautop
        print *,'    max base-state difference (parent - nest):  th0 = ',maxdth,'  pi0 = ',maxdpi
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
!  Make sure the parent records that bracket [t1,t2] (nest time) are loaded

      subroutine nest_need(t1,t2)

      double precision, intent(in) :: t1,t2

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
#endif
      end subroutine reread_times

!-----------------------------------------------------------------------
!  Read parent record r, interpolate to the nest grid, store in slot s

      subroutine load_rec(r,s)

      integer, intent(in) :: r,s

      integer :: ncid,n,i,j
      real, allocatable, dimension(:,:,:) :: buf
      real, dimension(nk) :: zero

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
      do n=1,numq
        if( qhas(n) )then
          call rdbuf(ncid,'q_'//trim(qnm(n)),r,buf)
          call interp3(buf,pnx,pny,pnz,bq(ib,jb,1,n,s),ib,ie,jb,je,nk,ixs,wxs,jys,wys,kzs,wzs,zero)
        endif
      enddo
      deallocate( buf )

#ifdef NETCDF
      if( myid.eq.0 ) call ncchk( nf90_close(ncid) )
#endif

      srec(s) = r
      stim(s) = ptime(r)

      end subroutine load_rec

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

      call nest_need(0.0d0,0.0d0)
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
        integer :: i,j,k
        do k=1,nk+1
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

  END MODULE nest_module

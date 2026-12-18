  MODULE tmove_module

!-----------------------------------------------------------------------
!  A moving domain over terrain:  imove = 1 with the terrain from the
!  external data (ext_read = 1, ext_terrain = 1).
!
!  The domain moves at (umove,vmove) over the external terrain, so the
!  terrain moves through the grid:  at each time, CM1's terrain is the
!  external terrain at the domain's position (ext_terrain_at, extdata.F).
!
!  The coordinate moves with the ground (arbitrary Lagrangian-Eulerian):
!  the levels  z = zs + sigma*(zt - zs)/zt  rise and fall with zs at
!  the grid velocity  wg = dzsdt*(zt - sigma)/zt,  and the fields stay
!  on them;  nothing is interpolated between levels.
!
!   - tmove_bc (before each step):  dzsdt, the rate at which the ground
!     rises at each grid point during the step.  The lower boundary
!     condition is w = u.grad(zs) + dzsdt (bcwsfc, bc.F);  the
!     divergence (sound.F, getdiv) includes the ground's motion.
!
!   - during the step:  the grid velocity is taken out of the vertical
!     mass fluxes of advection (tmove_gridvel:  solve2.F, getdivx;  and
!     the pressure advection in sound.F), so fields are advected relative
!     to the moving levels.  theta and pi are advected as full fields;
!     the base state is held at the old heights within the step, so its
!     change at each point (wg times its vertical gradient) is taken out
!     of the theta' and pi' tendencies (tmove_baserate).
!
!   - tmove_step (after the step):  the terrain at the new position, the
!     coordinate (zh, zf and the metric terms, as init_terrain and
!     param), the base state of each column (the sounding at the new
!     heights, as base.F), the change of the base state given back, and
!     theta', pi' split exactly about the new base state;  pressure and
!     density from the new fields (as solve2.F).
!
!  The fields are not moved between levels;  tendencies kept from one
!  step to the next (radiation, eqtset = 2) are applied at the moved
!  levels.
!-----------------------------------------------------------------------

  implicit none

  private
  public :: tmove_gridvel,tmove_baserate,tmove_sounding, tmove_bc, tmove_step

  ! the sounding (input_sounding_ext, isnd = 7;  saved by base.F)
  integer :: nsnd = 0
  real, allocatable, dimension(:) :: zsnd,thsnd,usnd,vsnd,psnd,tsnd,rhsnd
  real :: pisfc,thvsfc

  CONTAINS

!-----------------------------------------------------------------------
!  base.F (isnd = 7):  the sounding, after its processing, before it is
!  interpolated to the grid

      subroutine tmove_sounding(n,z,th,u,v,p,t,rh,pi_sfc,thv_sfc)
      integer, intent(in) :: n
      real, intent(in), dimension(*) :: z,th,u,v,p,t,rh
      real, intent(in) :: pi_sfc,thv_sfc

      if( allocated(zsnd) ) deallocate( zsnd,thsnd,usnd,vsnd,psnd,tsnd,rhsnd )
      nsnd = n
      allocate( zsnd(n),thsnd(n),usnd(n),vsnd(n),psnd(n),tsnd(n),rhsnd(n) )
      zsnd  = z(1:n)
      thsnd = th(1:n)
      usnd  = u(1:n)
      vsnd  = v(1:n)
      psnd  = p(1:n)
      tsnd  = t(1:n)
      rhsnd = rh(1:n)
      pisfc  = pi_sfc
      thvsfc = thv_sfc

      end subroutine tmove_sounding

!-----------------------------------------------------------------------
!  Before a step:  dzsdt from the terrain at the end of the step (the
!  domain position after the step is (dlx,dly) + dbldt*(umove,vmove),
!  as in cm1.F)

      subroutine tmove_bc(dt,dbldt,dlx,dly,xh,yh,zs,gz,dzdx,dzdy,ua,va,wa,u3d,v3d,w3d)
      use input
      use ext_module, only : ext_terrain_at
      use bc_module, only : bcwsfc,bc2d
      implicit none

      real, intent(in) :: dt
      double precision, intent(in) :: dbldt,dlx,dly
      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(jb:je) :: yh
      real, intent(in), dimension(ib:ie,jb:je) :: zs
      real, intent(in), dimension(itb:ite,jtb:jte) :: gz,dzdx,dzdy
      real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua,u3d
      real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va,v3d
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wa,w3d

      real, dimension(ib:ie,jb:je) :: zn
      integer :: i,j

      if( .not. allocated(dzsdt) )then
        allocate( dzsdt(ib:ie,jb:je) )
        dzsdt = 0.0
      endif

      ! (ghost points included:  no boundary conditions, see terrain_metrics)
      call ext_terrain_at(xh,yh,dlx+dbldt*dble(umove),dly+dbldt*dble(vmove),zn)

      do j=jb,je
      do i=ib,ie
        dzsdt(i,j) = (zn(i,j)-zs(i,j))/dt
      enddo
      enddo

      ! w at the ground for this step (as getset does on a restart):  the
      ! value left from the last step is for the terrain's old position and
      ! the old dzsdt
      call bcwsfc(gz,dzdx,dzdy,ua,va,wa)
      call bc2d(wa(ib,jb,1))
      call bcwsfc(gz,dzdx,dzdy,u3d,v3d,w3d)
      call bc2d(w3d(ib,jb,1))

      end subroutine tmove_bc

!-----------------------------------------------------------------------
!  After a step (mode = 1):  the terrain at the domain's new position
!  (dlx,dly), the coordinate, the base state, and theta', pi' about the
!  new base state.
!  After a restart (mode = 2):  the terrain, coordinate and base state at
!  the restart position (the fields in the restart file are on those
!  levels, relative to that base state).

      subroutine tmove_step(mode,dt,dlx,dly,xh,yh,uh,uf,vh,vf,sigma,sigmaf,               &
                 zh,zf,zs,gz,rgz,gzu,rgzu,gzv,rgzv,dzdx,dzdy,gx,gxu,gy,gyv,               &
                 mh,rmh,mf,rmf,c1,c2,tauh,taus,tauf,                                      &
                 pi0,prs0,rho0,thv0,th0,rth0,qv0,qc0,qi0,rr0,rf0,rrf0,t0,rh0,              &
                 rho0s,pi0s,prs0s,rth0s,u0,v0,thrd,                                       &
                 ua,u3d,va,v3d,wa,w3d,ppi,pp3d,tha,th3d,ppx,qa,q3d,tkea,tke3d,pta,pt3d,    &
                 rho,rr,rf,prs,                                                            &
                 reqs_u,reqs_v,reqs_p,n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2,            &
                 uw31,uw32,ue31,ue32,us31,us32,un31,un32,                                 &
                 vw31,vw32,ve31,ve32,vs31,vs32,vn31,vn32,                                 &
                 west,newwest,east,neweast,south,newsouth,north,newnorth,                 &
                 pw1,pw2,pe1,pe2,ps1,ps2,pn1,pn2,nw1,nw2,ne1,ne2,sw1,sw2,se1,se2,reqs_s)
      use input
      use constants
      use bc_module
      use comm_module
      use misclibs, only : setrho
      use init_terrain_module, only : terrain_metrics
      use ext_module, only : ext_terrain_at,ext_terrain_store
      use nest_module, only : nest_newbase
      use fsbm_cm1, only : fsbm_tho,fsbm_qvo
#ifdef MPI
      use mpi
#endif
      implicit none

      integer, intent(in) :: mode
      real, intent(in) :: dt
      double precision, intent(in) :: dlx,dly
      real, intent(in), dimension(ib:ie) :: xh,uh
      real, intent(in), dimension(ib:ie+1) :: uf
      real, intent(in), dimension(jb:je) :: yh,vh
      real, intent(in), dimension(jb:je+1) :: vf
      real, intent(in), dimension(kb:ke) :: sigma
      real, intent(in), dimension(kb:ke+1) :: sigmaf
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: zh,mh,rmh,c1,c2,tauh,taus
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: zf,mf,rmf,tauf
      real, intent(inout), dimension(ib:ie,jb:je) :: zs
      real, intent(inout), dimension(itb:ite,jtb:jte) :: gz,rgz,gzu,rgzu,gzv,rgzv,dzdx,dzdy
      real, intent(inout), dimension(itb:ite,jtb:jte,ktb:kte) :: gx,gxu,gy,gyv
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: pi0,prs0,rho0,thv0,th0,rth0,qv0,qc0,qi0,  &
                                                           rr0,rf0,rrf0,t0,rh0
      real, intent(inout), dimension(ib:ie,jb:je) :: rho0s,pi0s,prs0s,rth0s
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: u0,ua,u3d
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: v0,va,v3d
      real, intent(inout), dimension(ibb2:ibe2,jbb2:jbe2,kbb2:kbe2) :: thrd
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wa,w3d
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: ppi,pp3d,tha,th3d,ppx,rho,rr,rf,prs
      real, intent(inout), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qa,q3d
      real, intent(inout), dimension(ibt:iet,jbt:jet,kbt:ket) :: tkea,tke3d
      real, intent(inout), dimension(ibp:iep,jbp:jep,kbp:kep,npt) :: pta,pt3d
      integer, intent(inout), dimension(rmp) :: reqs_u,reqs_v,reqs_p
      real, intent(inout), dimension(cmp,cmp,kmt+1) :: n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2
      real, intent(inout), dimension(cmp,jmp,kmp) :: uw31,uw32,ue31,ue32
      real, intent(inout), dimension(imp+1,cmp,kmp) :: us31,us32,un31,un32
      real, intent(inout), dimension(cmp,jmp+1,kmp) :: vw31,vw32,ve31,ve32
      real, intent(inout), dimension(imp,cmp,kmp) :: vs31,vs32,vn31,vn32
      real, intent(inout), dimension(cmp,jmp) :: west,newwest,east,neweast
      real, intent(inout), dimension(imp,cmp) :: south,newsouth,north,newnorth
      real, intent(inout), dimension(jmp,kmp) :: pw1,pw2,pe1,pe2
      real, intent(inout), dimension(imp,kmp) :: ps1,ps2,pn1,pn2
      real, intent(inout), dimension(kmt) :: nw1,nw2,ne1,ne2,sw1,sw2,se1,se2
      integer, intent(inout), dimension(rmp) :: reqs_s

      real, dimension(ib:ie,jb:je) :: zso
      integer :: i,j,k,n
      logical :: chg,dopt
#ifdef MPI
      logical :: chgall
      integer :: ierr
#endif

      ! the terrain at the new position
      do j=jb,je
      do i=ib,ie
        zso(i,j) = zs(i,j)
      enddo
      enddo
      call ext_terrain_store(xh,yh,dlx,dly,zs)

      chg = .false.
      do j=jb,je
      do i=ib,ie
        if( zs(i,j).ne.zso(i,j) ) chg = .true.
      enddo
      enddo
#ifdef MPI
      call MPI_ALLREDUCE(chg,chgall,1,MPI_LOGICAL,MPI_LOR,MPI_COMM_WORLD,ierr)
      chg = chgall
#endif
      if( .not. chg )then
        call tmove_bc(dt,dble(dt),dlx,dly,xh,yh,zs,gz,dzdx,dzdy,ua,va,wa,u3d,v3d,w3d)
        return
      endif

      ! the change of the base state at each point during the step, taken
      ! out of the theta' and pi' tendencies (tmove_baserate in solve2.F,
      ! sound.F), back in before the exact split about the new base state
      ! (old heights and base state here, before they are updated)
      if( mode.eq.1 )then
        call tmove_baserate(th3d,th0,zh,sigma,dt,ib,ie,jb,je)
        call tmove_baserate(tha ,th0,zh,sigma,dt,ib,ie,jb,je)
        call tmove_baserate(pp3d,pi0,zh,sigma,dt,ib,ie,jb,je)
        call tmove_baserate(ppi ,pi0,zh,sigma,dt,ib,ie,jb,je)
        call tmove_baserate(ppx ,pi0,zh,sigma,dt,ib,ie,jb,je)
        ! FSBM:  the previous step's full theta and qv at each point (the
        ! dynamic change of supersaturation is the change at the point
        ! since then) to the point's new height, as theta' and pi' above
        if( ptype.eq.60 )then
          if( minval(fsbm_tho(1:ni,1:nj,1:nk)).gt.0.0 )then
            call tmove_shiftold(fsbm_tho,zh,sigma,dt)
            call tmove_shiftold(fsbm_qvo,zh,sigma,dt)
          endif
        endif
      endif

      ! the coordinate (init_terrain, param.F;  zs is the external terrain
      ! at the ghost points too)
      call terrain_metrics(uh,uf,vh,vf,sigma,sigmaf,zh,zf,zs,         &
                           gz,rgz,gzu,rgzu,gzv,rgzv,dzdx,dzdy,        &
                           gx,gxu,gy,gyv,reqs_p,                      &
                           west,newwest,east,neweast,                 &
                           south,newsouth,north,newnorth)
      call vert_metrics(zh,zf,mh,rmh,mf,rmf,c1,c2,tauh,taus,tauf)

      dopt = ( iptra.eq.1 )

    IF( mode.eq.1 )THEN

      ! The coordinate surfaces moved with the ground during the step (the
      ! grid velocity is in the vertical mass fluxes:  solve2.F, getdivx,
      ! sound.F), so every field is already at its new height.  Theta and
      ! pi are split again about the new base state:  full fields first.
      do k=1,nk
      do j=jb,je
      do i=ib,ie
        th3d(i,j,k) = th3d(i,j,k)+th0(i,j,k)
        pp3d(i,j,k) = pp3d(i,j,k)+pi0(i,j,k)
        tha(i,j,k)  = tha(i,j,k) +th0(i,j,k)
        ppi(i,j,k)  = ppi(i,j,k) +pi0(i,j,k)
        ppx(i,j,k)  = ppx(i,j,k) +pi0(i,j,k)
      enddo
      enddo
      enddo

    ENDIF

      ! the base state of each column (base.F)
      call tmove_base(zh,c1,c2,pi0,prs0,rho0,thv0,th0,rth0,qv0,qc0,qi0,rr0,rf0,rrf0,t0,rh0,  &
                      rho0s,pi0s,prs0s,rth0s,u0,v0,thrd,                                    &
                      reqs_u,reqs_v,n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2,                &
                      uw31,uw32,ue31,ue32,us31,us32,un31,un32,                             &
                      vw31,vw32,ve31,ve32,vs31,vs32,vn31,vn32)
      call nest_newbase(th0,pi0)
      ! (as getset on a restart)
      call bcu(u0)
      call bcv(v0)

    IF( mode.eq.1 )THEN

      ! theta', pi' about the new base state
      do k=1,nk
      do j=jb,je
      do i=ib,ie
        th3d(i,j,k) = th3d(i,j,k)-th0(i,j,k)
        pp3d(i,j,k) = pp3d(i,j,k)-pi0(i,j,k)
        tha(i,j,k)  = tha(i,j,k) -th0(i,j,k)
        ppi(i,j,k)  = ppi(i,j,k) -pi0(i,j,k)
        ppx(i,j,k)  = ppx(i,j,k) -pi0(i,j,k)
      enddo
      enddo
      enddo

      ! the lateral boundary conditions (as getset does on a restart)
      call bcs(th3d)
      call bcs(tha)
      call bcs(pp3d)
      call bcs(ppi)
      call bcs(ppx)
      call bcw(w3d,1)
      call bcw(wa,1)
      if( imoist.eq.1 )then
        do n=1,numq
          call bcs(q3d(ibm,jbm,kbm,n))
          call bcs(qa(ibm,jbm,kbm,n))
        enddo
      endif
      if( idoles .and. iusetke )then
        call bcw(tke3d,1)
        call bcw(tkea,1)
        ! at the ground, tke = tke at k = 2 (as getset):  every point, so
        ! the ghost points agree with the neighbours' interior
        do j=jb,je
        do i=ib,ie
          tke3d(i,j,1) = tke3d(i,j,2)
          tkea(i,j,1)  = tkea(i,j,2)
        enddo
        enddo
        call bc2d(tke3d(ib,jb,1))
        call bc2d(tkea(ib,jb,1))
      endif
      if( dopt )then
        do n=1,npt
          call bcs(pt3d(ib,jb,kb,n))
          call bcs(pta(ib,jb,kb,n))
        enddo
      endif

      ! u, v:  the ghost points from the neighbours (all of them, corners
      ! included), and the "a" arrays equal to the "3d" arrays
      call fill_u(u3d,reqs_u,n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2,uw31,uw32,ue31,ue32,us31,us32,un31,un32)
      call fill_v(v3d,reqs_v,n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2,vw31,vw32,ve31,ve32,vs31,vs32,vn31,vn32)
      ua = u3d
      va = v3d

      ! pressure and density from the new theta and pi (as solve2.F at the
      ! end of the step):  the full fields changed above (the change of the
      ! base state during the step, given back);  then rr, rf (setrho)
      if( imoist.eq.1 )then
        do k=1,nk
        do j=1,nj
        do i=1,ni
          prs(i,j,k)=p00*((pi0(i,j,k)+pp3d(i,j,k))**cpdrd)
          rho(i,j,k)=prs(i,j,k)                         &
             /( (th0(i,j,k)+th3d(i,j,k))*(pi0(i,j,k)+pp3d(i,j,k))     &
               *(rd+max(0.0,q3d(i,j,k,nqv))*rv) )
        enddo
        enddo
        enddo
      else
        do k=1,nk
        do j=1,nj
        do i=1,ni
          prs(i,j,k)=p00*((pi0(i,j,k)+pp3d(i,j,k))**cpdrd)
          rho(i,j,k)=prs(i,j,k)   &
             /(rd*(th0(i,j,k)+th3d(i,j,k))*(pi0(i,j,k)+pp3d(i,j,k)))
        enddo
        enddo
        enddo
      endif

      call setrho(rho,rr,rf,c1,c2,                                 &
                  pw1,pw2,pe1,pe2,ps1,ps2,pn1,pn2,                 &
                  nw1,nw2,ne1,ne2,sw1,sw2,se1,se2,reqs_s)

    ENDIF

    IF( mode.eq.2 .and. idoles .and. iusetke )THEN

      ! the ghost points of tke as after a step (the corners:  bcw fills
      ! them from the neighbouring ghost rows, so twice, as in a run:
      ! here and in getset)
      call bcw(tke3d,1)
      call bcw(tkea,1)

    ENDIF

      ! dzsdt and w at the ground for the coordinate now (used before the next
      ! step by sfc_and_turb, and by getset on a restart), with the last dt
      call tmove_bc(dt,dble(dt),dlx,dly,xh,yh,zs,gz,dzdx,dzdy,ua,va,wa,u3d,v3d,w3d)


      end subroutine tmove_step

!-----------------------------------------------------------------------
!  mh, mf, c1, c2 and the Rayleigh damping coefficients (as param.F)

      subroutine vert_metrics(zh,zf,mh,rmh,mf,rmf,c1,c2,tauh,taus,tauf)
      use input
      use constants
      implicit none

      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
      real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: mh,rmh,c1,c2,tauh,taus
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: mf,rmf,tauf

      integer :: i,j,k

      do k=kb,ke
      do j=jb,je
      do i=ib,ie
        mh(i,j,k)=dz/(zf(i,j,k+1)-zf(i,j,k))
        rmh(i,j,k)=1.0/mh(i,j,k)
      enddo
      enddo
      enddo

      do k=kb+1,ke
      do j=jb,je
      do i=ib,ie
        mf(i,j,k)=dz/(zh(i,j,k)-zh(i,j,k-1))
      enddo
      enddo
      enddo

      do j=jb,je
      do i=ib,ie
        mf(i,j,0)=mf(i,j,1)
        mf(i,j,nk+2)=mf(i,j,nk+1)
      enddo
      enddo

      do k=kb,ke+1
      do j=jb,je
      do i=ib,ie
        rmf(i,j,k)=1.0/mf(i,j,k)
      enddo
      enddo
      enddo

      do k=1,nk+1
      do j=jb,je
      do i=ib,ie
        c2(i,j,k)=(zf(i,j,k)-zh(i,j,k-1))/(zh(i,j,k)-zh(i,j,k-1))
        c1(i,j,k)=1.0-c2(i,j,k)
      enddo
      enddo
      enddo

      if( (irdamp.ge.1).and.(zd.lt.maxz) )then
        do j=jb,je
        do i=ib,ie
          do k=1,nk
            tauh(i,j,k)=0.0
            taus(i,j,k)=0.0
            if(zh(i,j,k).gt.zd)then
            tauh(i,j,k)=0.5*(1.0-cos(pi*(zh(i,j,k)-zd)/(zf(i,j,nk+1)-zd)))
            taus(i,j,k)=tauh(i,j,k)
            endif
          enddo
          do k=1,nk+1
            tauf(i,j,k)=0.0
            if(zf(i,j,k).gt.zd)then
            tauf(i,j,k)=0.5*(1.0-cos(pi*(zf(i,j,k)-zd)/(zf(i,j,nk+1)-zd)))
            endif
          enddo
        enddo
        enddo
      endif

      end subroutine vert_metrics

!-----------------------------------------------------------------------
!  The base state of every column from the sounding (base.F, isnd = 7,
!  with terrain), for the current zh

      subroutine tmove_base(zh,c1,c2,pi0,prs0,rho0,thv0,th0,rth0,qv0,qc0,qi0,rr0,rf0,rrf0,t0,rh0,  &
                            rho0s,pi0s,prs0s,rth0s,u0,v0,thrd,                                    &
                            reqs_u,reqs_v,n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2,                &
                            uw31,uw32,ue31,ue32,us31,us32,un31,un32,                             &
                            vw31,vw32,ve31,ve32,vs31,vs32,vn31,vn32)
      use input
      use constants
      use cm1libs, only : rslf
      use autotrans_module, only : u0_gr,v0_gr
      implicit none

      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh,c1,c2
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: pi0,prs0,rho0,thv0,th0,rth0,qv0,qc0,qi0,  &
                                                           rr0,rf0,rrf0,t0,rh0
      real, intent(inout), dimension(ib:ie,jb:je) :: rho0s,pi0s,prs0s,rth0s
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: u0
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: v0
      real, intent(inout), dimension(ibb2:ibe2,jbb2:jbe2,kbb2:kbe2) :: thrd
      integer, intent(inout), dimension(rmp) :: reqs_u,reqs_v
      real, intent(inout), dimension(cmp,cmp,kmt+1) :: n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2
      real, intent(inout), dimension(cmp,jmp,kmp) :: uw31,uw32,ue31,ue32
      real, intent(inout), dimension(imp+1,cmp,kmp) :: us31,us32,un31,un32
      real, intent(inout), dimension(cmp,jmp+1,kmp) :: vw31,vw32,ve31,ve32
      real, intent(inout), dimension(imp,cmp,kmp) :: vs31,vs32,vn31,vn32

      integer :: i,j,k,kk,kdn,kup
      real :: zu,zv,frac,thsurf,qsurf,thvsurf

      if( nsnd.lt.2 )then
        if(myid.eq.0) print *,'  tmove_base:  no sounding (isnd = 7 is needed) '
        call stopcm1
      endif

      !$omp parallel do default(shared)   &
      !$omp private(i,j,k,kk,kdn,kup,zu,zv,frac,thsurf,qsurf,thvsurf)
      DO j=jb,je
      DO i=ib,ie

        if( zsnd(nsnd).lt.zh(i,j,nk) )then
          print *,'  tmove_base:  zmax of sounding < zmax of grid:  ',zsnd(nsnd),zh(i,j,nk)
          call stopcm1
        endif

        do k=1,nk
          kk = 1
          do while( zsnd(kk) .lt. zh(i,j,k) )
            kk = kk+1
          enddo
          kdn = kk-1
          kup = kk

          zu=0.5*(zh(max(ib,i-1),j,k)+zh(i,j,k))
          frac = (   zu        - zsnd(kdn) )   &
               / ( zsnd( kup ) - zsnd(kdn) )
          u0(i,j,k) =  usnd(kdn) + ( usnd(kup)- usnd(kdn))*frac

          zv=0.5*(zh(i,max(jb,j-1),k)+zh(i,j,k))
          frac = (   zv        - zsnd(kdn) )   &
               / ( zsnd( kup ) - zsnd(kdn) )
          v0(i,j,k) =  vsnd(kdn) + ( vsnd(kup)- vsnd(kdn))*frac

          frac = (   zh(i,j,k) - zsnd(kdn) )   &
               / ( zsnd( kup ) - zsnd(kdn) )
          th0(i,j,k) = thsnd(kdn) + (thsnd(kup)-thsnd(kdn))*frac
         prs0(i,j,k) =  psnd(kdn) + ( psnd(kup)- psnd(kdn))*frac
           t0(i,j,k) =  tsnd(kdn) + ( tsnd(kup)- tsnd(kdn))*frac
          rh0(i,j,k) = rhsnd(kdn) + (rhsnd(kup)-rhsnd(kdn))*frac
        enddo

        do k=1,nk
          qv0(i,j,k) = rh0(i,j,k)*rslf(prs0(i,j,k),t0(i,j,k))
        enddo

        do k=1,nk
          thv0(i,j,k)=th0(i,j,k)*(1.0+reps*qv0(i,j,k))/(1.0+qv0(i,j,k))
        enddo

        pi0(i,j,1)=pisfc-g*zh(i,j,1)/(cp*0.5*(thvsfc+thv0(i,j,1)))
        do k=2,nk
          pi0(i,j,k)=pi0(i,j,k-1)-g*(zh(i,j,k)-zh(i,j,k-1))   &
                                   /(cp*0.5*(thv0(i,j,k)+thv0(i,j,k-1)))
        enddo

        do k=1,nk
          prs0(i,j,k)=p00*(pi0(i,j,k)**(cp/rd))
        enddo

        if(imoist.eq.1)then
          do k=1,nk
            rh0(i,j,k)=qv0(i,j,k)/(rslf(prs0(i,j,k),th0(i,j,k)*pi0(i,j,k)))
          enddo
        endif

        ! ghost levels (extrapbcs)
        pi0(i,j,0)    = cgs1*pi0(i,j,1)+cgs2*pi0(i,j,2)+cgs3*pi0(i,j,3)
        pi0(i,j,nk+1) = cgt1*pi0(i,j,nk)+cgt2*pi0(i,j,nk-1)+cgt3*pi0(i,j,nk-2)
        prs0(i,j,0)    = cgs1*prs0(i,j,1)+cgs2*prs0(i,j,2)+cgs3*prs0(i,j,3)
        prs0(i,j,nk+1) = cgt1*prs0(i,j,nk)+cgt2*prs0(i,j,nk-1)+cgt3*prs0(i,j,nk-2)
        th0(i,j,0)    = cgs1*th0(i,j,1)+cgs2*th0(i,j,2)+cgs3*th0(i,j,3)
        th0(i,j,nk+1) = cgt1*th0(i,j,nk)+cgt2*th0(i,j,nk-1)+cgt3*th0(i,j,nk-2)
        qv0(i,j,0)    = cgs1*qv0(i,j,1)+cgs2*qv0(i,j,2)+cgs3*qv0(i,j,3)
        qv0(i,j,nk+1) = cgt1*qv0(i,j,nk)+cgt2*qv0(i,j,nk-1)+cgt3*qv0(i,j,nk-2)
        qc0(i,j,0)    = cgs1*qc0(i,j,1)+cgs2*qc0(i,j,2)+cgs3*qc0(i,j,3)
        qc0(i,j,nk+1) = cgt1*qc0(i,j,nk)+cgt2*qc0(i,j,nk-1)+cgt3*qc0(i,j,nk-2)
        qi0(i,j,0)    = cgs1*qi0(i,j,1)+cgs2*qi0(i,j,2)+cgs3*qi0(i,j,3)
        qi0(i,j,nk+1) = cgt1*qi0(i,j,nk)+cgt2*qi0(i,j,nk-1)+cgt3*qi0(i,j,nk-2)
        rh0(i,j,0)    = cgs1*rh0(i,j,1)+cgs2*rh0(i,j,2)+cgs3*rh0(i,j,3)
        rh0(i,j,nk+1) = cgt1*rh0(i,j,nk)+cgt2*rh0(i,j,nk-1)+cgt3*rh0(i,j,nk-2)

        ! (the rest as base.F after the sounding)
        if(imoist.eq.1)then
          do k=kb,ke
            thv0(i,j,k)=th0(i,j,k)*(1.0+reps*qv0(i,j,k))/(1.0+qv0(i,j,k)+qc0(i,j,k)+qi0(i,j,k))
          enddo
        else
          do k=kb,ke
            qv0(i,j,k)=0.0
            rh0(i,j,k)=0.0
            thv0(i,j,k)=th0(i,j,k)
          enddo
        endif

        pi0(i,j,0) = pi0(i,j,1)
        pi0(i,j,nk+1) = pi0(i,j,nk)
        th0(i,j,0) = th0(i,j,1)
        th0(i,j,nk+1) = th0(i,j,nk)
        prs0(i,j,0) = prs0(i,j,1)
        prs0(i,j,nk+1) = prs0(i,j,nk)
        qv0(i,j,0) = qv0(i,j,1)
        qv0(i,j,nk+1) = qv0(i,j,nk)

        do k=kb,ke
          prs0(i,j,k)=p00*(pi0(i,j,k)**cpdrd)
          rho0(i,j,k)=prs0(i,j,k)/(rd*th0(i,j,k)*pi0(i,j,k)*(1.0+qv0(i,j,k)*reps))
          t0(i,j,k)=th0(i,j,k)*pi0(i,j,k)
        enddo

        do k=kb,ke
          if(imoist.eq.1)then
            thv0(i,j,k)=(th0(i,j,k)+0.0)*(1.0+reps*max(0.0,qv0(i,j,k)))  &
                                        /(1.0+max(0.0,qv0(i,j,k))+max(0.0,qc0(i,j,k)+qi0(i,j,k)))
          else
            thv0(i,j,k)=th0(i,j,k)
          endif
        enddo

        rho0(i,j,0)    = cgs1*rho0(i,j,1)+cgs2*rho0(i,j,2)+cgs3*rho0(i,j,3)
        rho0(i,j,nk+1) = cgt1*rho0(i,j,nk)+cgt2*rho0(i,j,nk-1)+cgt3*rho0(i,j,nk-2)

        do k=kb,ke
          rr0(i,j,k)=1.0/rho0(i,j,k)
        enddo
        do k=2,nk
          rf0(i,j,k)=c1(i,j,k)*rho0(i,j,k-1)+c2(i,j,k)*rho0(i,j,k)
        enddo
        rf0(i,j,1) = cgs1*rho0(i,j,1)+cgs2*rho0(i,j,2)+cgs3*rho0(i,j,3)
        rf0(i,j,0)=rf0(i,j,1)
        rho0s(i,j) = rf0(i,j,1)
        rf0(i,j,nk+1) = cgt1*rho0(i,j,nk)+cgt2*rho0(i,j,nk-1)+cgt3*rho0(i,j,nk-2)
        do k=kb,ke
          rrf0(i,j,k)=1.0/rf0(i,j,k)
        enddo

        thsurf = cgs1*th0(i,j,1)+cgs2*th0(i,j,2)+cgs3*th0(i,j,3)
         qsurf = cgs1*qv0(i,j,1)+cgs2*qv0(i,j,2)+cgs3*qv0(i,j,3)
        thvsurf = thsurf*(1.0+qsurf*reps)/(1.0+qsurf)
        pi0s(i,j) = pi0(i,j,1)+zh(i,j,1)*g/(cp*0.5*(thvsurf+thv0(i,j,1)))
        prs0s(i,j) = p00*( pi0s(i,j)**(cp/rd) )
        rth0s(i,j) = thsurf**(-1)

        do k=kb,ke
          rth0(i,j,k)=1.0/th0(i,j,k)
        enddo

      ENDDO
      ENDDO

      if( kbe2.ge.nk .and. ibe2.eq.ie )then
        do k=kbb2,kbe2
        do j=jbb2,jbe2
        do i=ibb2,ibe2
          thrd(i,j,k)=th0(i,j,k)
        enddo
        enddo
        enddo
      endif

      ! base-state winds:  relative to the domain;  ghost points (base.F)
      if( allocated(u0_gr) )then
        do k=1,nk
        do j=1,nj+1
        do i=1,ni+1
          u0_gr(i,j,k)=u0(i,j,k)
          v0_gr(i,j,k)=v0(i,j,k)
        enddo
        enddo
        enddo
      endif
      do k=1,nk
      do j=1,nj+1
      do i=1,ni+1
        u0(i,j,k)=u0(i,j,k)-umove
        v0(i,j,k)=v0(i,j,k)-vmove
      enddo
      enddo
      enddo
      call fill_u(u0,reqs_u,n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2,uw31,uw32,ue31,ue32,us31,us32,un31,un32)
      call fill_v(v0,reqs_v,n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2,vw31,vw32,ve31,ve32,vs31,vs32,vn31,vn32)
      call ends_uv(u0,v0)
      if( allocated(u0_gr) )then
        call fill_u(u0_gr,reqs_u,n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2,uw31,uw32,ue31,ue32,us31,us32,un31,un32)
        call fill_v(v0_gr,reqs_v,n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2,vw31,vw32,ve31,ve32,vs31,vs32,vn31,vn32)
        call ends_uv(u0_gr,v0_gr)
      endif

      end subroutine tmove_base

!-----------------------------------------------------------------------
!  u0, v0 at k = 0 and nk+1 (base.F)

      subroutine ends_uv(u,v)
      use input
      implicit none
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: u
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: v
      integer :: i,j
      do j=jb,je
      do i=ib,ie+1
        u(i,j,0)    = cgs1*u(i,j,1)+cgs2*u(i,j,2)+cgs3*u(i,j,3)
        u(i,j,nk+1) = cgt1*u(i,j,nk)+cgt2*u(i,j,nk-1)+cgt3*u(i,j,nk-2)
      enddo
      enddo
      do j=jb,je+1
      do i=ib,ie
        v(i,j,0)    = cgs1*v(i,j,1)+cgs2*v(i,j,2)+cgs3*v(i,j,3)
        v(i,j,nk+1) = cgt1*v(i,j,nk)+cgt2*v(i,j,nk-1)+cgt3*v(i,j,nk-2)
      enddo
      enddo
      end subroutine ends_uv

!-----------------------------------------------------------------------
!  Ghost points of a u (v) array from its interior points (as base.F
!  for u0, v0)

      subroutine fill_u(u,reqs_u,n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2,uw31,uw32,ue31,ue32,us31,us32,un31,un32)
      use input
      use bc_module
      use comm_module
      implicit none
      real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: u
      integer, intent(inout), dimension(rmp) :: reqs_u
      real, intent(inout), dimension(cmp,cmp,kmt+1) :: n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2
      real, intent(inout), dimension(cmp,jmp,kmp) :: uw31,uw32,ue31,ue32
      real, intent(inout), dimension(imp+1,cmp,kmp) :: us31,us32,un31,un32

      call bcu(u)
#ifdef MPI
      call comm_3u_start(u,uw31,uw32,ue31,ue32,   &
                           us31,us32,un31,un32,reqs_u)
      call comm_3u_end(u,uw31,uw32,ue31,ue32,   &
                         us31,us32,un31,un32,reqs_u)
      call getcorneru3(u,n3w1(1,1,1),n3w2(1,1,1),n3e1(1,1,1),n3e2(1,1,1),  &
                         s3w1(1,1,1),s3w2(1,1,1),s3e1(1,1,1),s3e2(1,1,1))
      call bcu2(u)
#endif

      end subroutine fill_u

      subroutine fill_v(v,reqs_v,n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2,vw31,vw32,ve31,ve32,vs31,vs32,vn31,vn32)
      use input
      use bc_module
      use comm_module
      implicit none
      real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: v
      integer, intent(inout), dimension(rmp) :: reqs_v
      real, intent(inout), dimension(cmp,cmp,kmt+1) :: n3w1,n3w2,n3e1,n3e2,s3w1,s3w2,s3e1,s3e2
      real, intent(inout), dimension(cmp,jmp+1,kmp) :: vw31,vw32,ve31,ve32
      real, intent(inout), dimension(imp,cmp,kmp) :: vs31,vs32,vn31,vn32

      call bcv(v)
#ifdef MPI
      call comm_3v_start(v,vw31,vw32,ve31,ve32,   &
                           vs31,vs32,vn31,vn32,reqs_v)
      call comm_3v_end(v,vw31,vw32,ve31,ve32,   &
                         vs31,vs32,vn31,vn32,reqs_v)
      call getcornerv3(v,n3w1(1,1,1),n3w2(1,1,1),n3e1(1,1,1),n3e2(1,1,1),  &
                         s3w1(1,1,1),s3w2(1,1,1),s3e1(1,1,1),s3e2(1,1,1))
      call bcv2(v)
#endif

      end subroutine fill_v

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine tmove_gridvel(rrw,rf0,sigmaf,i1,i2,j1,j2)
!     The coordinate surfaces move with the ground:  z = zs + sigma*(zt-zs)/zt
!     rises at dzsdt*(zt-sigma)/zt.  This is taken out of the vertical
!     mass flux rrw (rho*J*sigma-dot), so that a field that stays at its
!     height (a resting atmosphere) is not carried through the coordinate
!     surfaces.  At the ground (k=1) the flux stays zero:  the coordinate
!     surface is the ground.
      use input, only : ib,ie,jb,je,kb,ke,nk,zt,rzt,dzsdt
      implicit none
      integer, intent(in) :: i1,i2,j1,j2
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: rrw
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: rf0
      real, intent(in), dimension(kb:ke+1) :: sigmaf
      integer :: i,j,k
      do k=2,nk
      do j=j1,j2
      do i=i1,i2
        rrw(i,j,k)=rrw(i,j,k)-rf0(i,j,k)*dzsdt(i,j)*(zt-sigmaf(k))*rzt
      enddo
      enddo
      enddo
      end subroutine tmove_gridvel

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine tmove_baserate(ten,base,zh,sigma,fac,i1,i2,j1,j2)
!     The base state (th0, pi0) is a function of height;  at a point of the
!     moving coordinate it changes at wg*d(base)/dz, wg = dzsdt*(zt-sigma)/zt.
!     ten = ten + fac*wg*d(base)/dz.  With fac = -1 in the tendencies of
!     theta' and pi' during a step (the full fields are advected through
!     the moving coordinate, so without it theta' and pi' would take on
!     the change of the base state, as if it were a perturbation, until
!     the base state is updated after the step);  with fac = dt after the
!     step, to give it back before the exact split about the new base.
      use input, only : ib,ie,jb,je,kb,ke,nk,zt,rzt,dzsdt
      implicit none
      integer, intent(in) :: i1,i2,j1,j2
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: ten
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: base,zh
      real, intent(in), dimension(kb:ke) :: sigma
      real, intent(in) :: fac
      integer :: i,j,k,k1,k2
      do k=1,nk
        k1 = max(k-1,1)
        k2 = min(k+1,nk)
        do j=j1,j2
        do i=i1,i2
          ten(i,j,k) = ten(i,j,k) + fac*dzsdt(i,j)*(zt-sigma(k))*rzt   &
                      *(base(i,j,k2)-base(i,j,k1))/(zh(i,j,k2)-zh(i,j,k1))
        enddo
        enddo
      enddo
      end subroutine tmove_baserate

!-----------------------------------------------------------------------

      subroutine tmove_shiftold(a,zh,sigma,dt)
!     A field kept at the interior points from the previous step (FSBM's
!     theta and qv) to the new heights of the moving coordinate:
!     a = a + dt*wg*da/dz (tmove_baserate with the field as its own base).
      use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk
      implicit none
      real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: a
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
      real, intent(in), dimension(kb:ke) :: sigma
      real, intent(in) :: dt
      real, dimension(:,:,:), allocatable :: b
      allocate( b(ib:ie,jb:je,kb:ke) )
      b = a
      call tmove_baserate(a,b,zh,sigma,dt,1,ni,1,nj)
      deallocate( b )
      end subroutine tmove_shiftold

  END MODULE tmove_module

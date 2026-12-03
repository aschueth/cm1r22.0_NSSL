  MODULE statpack_module

  implicit none

  private
  public :: statpack,setup_stat_vars

  CONTAINS

      subroutine statpack(mtime,nrec,ndt,dt,dtlast,rtime,adt,acfl,cloudvar,   &
                          qname,budname,qbudget,asq,bsq,                      &
                          name_stat,desc_stat,unit_stat,                      &
                          xh,rxh,uh,ruh,xf,uf,yh,vh,rvh,vf,zh,mh,rmh,zf,mf,   &
                          zs,rgzu,rgzv,rds,sigma,rdsf,sigmaf,                 &
                          rstat,pi0,rho0,thv0,th0,qv0,u0,v0,                  &
                          dum1,dum2,dum3,dum4,dum5,rho  ,prs,                 &
                          ua,va,wa,ppi,tha,qa,vq  ,kmh,kmv,khh,khv,tkea,      &
                          xkzh,xkzq,xkzm,pbl3d,                               &
                          pta,u10,v10,hpbl,prate,reset,nstatout,restarted)

      use input
      use constants, only : p00,cpdrd,reps
      use maxmin_module, only : maxmin,maxmin2d
      use cm1libs , only : rslf,rsif
      use autotrans_module, only : X_kal,P_kal,X_lqg
#ifdef NETCDF
      use writeout_nc_module, only : writestat_nc
#endif
#ifdef MPI
      use mpi
#endif
      implicit none

      double precision, intent(in) :: mtime
      integer, intent(inout) :: nrec
      integer :: ndt
      real :: dt,dtlast,rtime
      double precision :: adt,acfl
      logical, dimension(maxq) :: cloudvar
      character(len=3), dimension(maxq) :: qname
      character(len=6), dimension(maxq) :: budname
      double precision, dimension(nbudget) :: qbudget
      double precision, dimension(numq) :: asq,bsq
      character(len=40), intent(in), dimension(maxvars) :: name_stat,desc_stat,unit_stat
      real, dimension(ib:ie) :: xh,rxh,uh,ruh
      real, dimension(ib:ie+1) :: xf,uf
      real, dimension(jb:je) :: yh,vh,rvh
      real, dimension(jb:je+1) :: vf
      real, dimension(ib:ie,jb:je,kb:ke) :: zh,mh,rmh
      real, dimension(ib:ie,jb:je,kb:ke+1) :: zf,mf
      real, intent(in), dimension(ib:ie,jb:je) :: zs
      real, intent(in), dimension(itb:ite,jtb:jte) :: rgzu,rgzv
      real, intent(in), dimension(kb:ke) :: rds,sigma
      real, intent(in), dimension(kb:ke+1) :: rdsf,sigmaf
      real, dimension(stat_out) :: rstat
      real, dimension(ib:ie,jb:je,kb:ke) :: pi0,rho0,thv0,th0,qv0
      real, dimension(ib:ie,jb:je,kb:ke) :: dum1,dum2,dum3,dum4,dum5,rho,prs
      real, dimension(ib:ie+1,jb:je,kb:ke) :: u0,ua
      real, dimension(ib:ie,jb:je+1,kb:ke) :: v0,va
      real, dimension(ib:ie,jb:je,kb:ke+1) :: wa
      real, dimension(ib:ie,jb:je,kb:ke) :: ppi,tha
      real, dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qa,vq
      real, dimension(ibc:iec,jbc:jec,kbc:kec) :: kmh,kmv,khh,khv
      real, dimension(ibt:iet,jbt:jet,kbt:ket) :: tkea
      real, intent(in), dimension(ibb:ieb,jbb:jeb,kbb:keb) :: xkzh,xkzq,xkzm
      real, intent(in), dimension(ibpbl:iepbl,jbpbl:jepbl,kbpbl:kepbl,npbl3d) :: pbl3d
      real, dimension(ibp:iep,jbp:jep,kbp:kep,npt) :: pta
      real, intent(in), dimension(ibl:iel,jbl:jel) :: u10,v10,hpbl
      real, intent(in), dimension(ib:ie,jb:je) :: prate
      logical, intent(inout) :: reset
      integer, intent(in) :: nstatout
      logical, intent(in) :: restarted

!-----------------------------------------------------------------------

      integer :: i,j,k,n,nstat,nloop,nkm,kmin,kmax
      character(len=6) :: text1,text2
      real :: qvs,zlev,r1,r2
#ifdef MPI
      double precision, dimension(nbudget) :: cfoo
      double precision, dimension(numq) :: afoo,bfoo
      integer :: ierr
#endif

!-----------------------------------------------------------------------
#ifdef MPI
      cfoo = 0.0
      call MPI_REDUCE(qbudget(1),cfoo(1),nbudget,MPI_DOUBLE_PRECISION,MPI_SUM,0,  &
                      MPI_COMM_WORLD,ierr)
      if( myid.eq.0 )then
        do n=1,nbudget
          qbudget(n)=cfoo(n)
        enddo
      else
        qbudget = 0.0
      endif
      if( imoist.eq.1 )then
        afoo = 0.0
        call MPI_REDUCE(asq(1),afoo(1),numq,MPI_DOUBLE_PRECISION,MPI_SUM,0,  &
                        MPI_COMM_WORLD,ierr)
        if( myid.eq.0 )then
          do n=1,numq
            asq(n)=afoo(n)
          enddo
        else
          asq = 0.0
        endif
        bfoo = 0.0
        call MPI_REDUCE(bsq(1),bfoo(1),numq,MPI_DOUBLE_PRECISION,MPI_SUM,0,  &
                        MPI_COMM_WORLD,ierr)
        if( myid.eq.0 )then
          do n=1,numq
            bsq(n)=bfoo(n)
          enddo
        else
          bsq = 0.0
        endif
      endif
#endif
!-----------------------------------------------------------------------

  dostats:  &
  IF( stat_out.gt.0 )THEN

      nstat = 1

      rstat(nstat) = mtime

    IF( adapt_dt.eq.1 )THEN
      nstat = nstat+1
      rstat(nstat) = sngl(  adt/float(max(1,ndt)) )
      if( .not. restarted )then
        acfl         = sngl( acfl/float(max(1,ndt)) )
        reset = .true.
      endif
    ENDIF

      if(stat_w.eq.1) call maxmin(ni,nj,nk+1,wa,nstat,rstat,kmin,kmax,'WMAX  ','WMIN  ')

      if( stat_w.eq.1 .and. (.not. terrain_flag) )then
        nstat = nstat + 1
        rstat(nstat) = zf(1,1,kmax)
        nstat = nstat + 1
        rstat(nstat) = zf(1,1,kmin)
      endif

      wlevs:  &
      if( stat_wlevs.eq.1 .and. maxz.ge.10000.0 )then
        wloop:  do nloop = 1 , 5
          if(     nloop.eq.1 )then
            text1 = 'WMX0.5'
            text2 = 'WMN0.5'
            zlev = 500.0
          elseif( nloop.eq.2 )then
            text1 = 'WMX1  '
            text2 = 'WMN1  '
            zlev = 1000.0
          elseif( nloop.eq.3 )then
            text1 = 'WMX2.5'
            text2 = 'WMN2.5'
            zlev = 2500.0
          elseif( nloop.eq.4 )then
            text1 = 'WMX5  '
            text2 = 'WMN5  '
            zlev = 5000.0
          elseif( nloop.eq.5 )then
            text1 = 'WMX10 '
            text2 = 'WMN10 '
            zlev = 10000.0
          endif
          if( zlev.lt.sigmaf(nk+1) )then
            nkm = nk+1
            IF(.not.terrain_flag)THEN
              ! without terrain:
              do while( sigmaf(nkm).gt.zlev .and. nkm.gt.1 )
                nkm = nkm-1
              enddo
              ! dum1(i,j,1) = wa(i,j,nkm)+(wa(i,j,nkm+1)-wa(i,j,nkm))  &
              !                          *(         zlev-sigmaf(nkm))  &
              !                          /(sigmaf(nkm+1)-sigmaf(nkm))
              r2 = (zlev-sigmaf(nkm))/(sigmaf(nkm+1)-sigmaf(nkm))
              r1 = 1.0-r2
              do j=1,nj
              do i=1,ni
                dum1(i,j,1) = r1*wa(i,j,nkm)+r2*wa(i,j,nkm+1)
              enddo
              enddo
            ELSE
              ! with terrain:
              do j=1,nj
              do i=1,ni
                nkm = nk+1
                do while( zf(i,j,nkm)-zs(i,j).gt.zlev .and. nkm.ge.1 )
                  nkm = nkm-1
                enddo
                r2 = (zlev-(zf(i,j,nkm)-zs(i,j)))/(zf(i,j,nkm+1)-zf(i,j,nkm))
                r1 = 1.0-r2
                dum1(i,j,1) = r1*wa(i,j,nkm)+r2*wa(i,j,nkm+1)
              enddo
              enddo
            ENDIF
          else
            do j=1,nj
            do i=1,ni
              dum1(i,j,1) = 0.0
            enddo
            enddo
          endif
          call maxmin2d(ni,nj,dum1(ib,jb,1),nstat,rstat,text1,text2)
        enddo  wloop
      endif  wlevs

      if(stat_u.eq.1)then
        call maxmin(ni+1,nj,nk,ua,nstat,rstat,kmin,kmax,'UMAX  ','UMIN  ')
        call maxmin2d(ni+1,nj,ua(ib,jb,1),nstat,rstat,'SUMAX ','SUMIN ')
      endif
      if(stat_v.eq.1)then
        call maxmin(ni,nj+1,nk,va,nstat,rstat,kmin,kmax,'VMAX  ','VMIN  ')
!!!      if(myid.eq.0) print *,'  umax:',rstat(nstat)+rstat(nstat-1),rstat(nstat-4)+rstat(nstat-5),rstat(nstat-1)-rstat(nstat-5)
        call maxmin2d(ni,nj+1,va(ib,jb,1),nstat,rstat,'SVMAX ','SVMIN ')
      endif
      if(stat_rmw.eq.1)then
        call getrmw(nstat,rstat,xh,zh,ua,va)
      endif
 
      if(stat_pipert.eq.1) call maxmin(ni,nj,nk,ppi,nstat,rstat,kmin,kmax,'PPIMAX','PPIMIN')

      if(stat_prspert.eq.1)then
!$omp parallel do default(shared)  &
!$omp private(i,j,k)
        do k=1,nk
        do j=1,nj
        do i=1,ni
          dum2(i,j,k)=prs(i,j,k)-p00*(pi0(i,j,k)**cpdrd)
        enddo
        enddo
        enddo
        call maxmin(ni,nj,nk,dum2,nstat,rstat,kmin,kmax,'PPMAX ','PPMIN ')
      endif

      if(stat_thpert.eq.1)then
        call maxmin(ni,nj,nk,tha,nstat,rstat,kmin,kmax,'THPMAX','THPMIN')
        call maxmin2d(ni,nj,tha(ib,jb,1),nstat,rstat,'STHPMX','STHPMN')
      endif

      if(imoist.eq.1.and.stat_q.eq.1)then
        do n=1,numq
          text1='MAX   '
          text2='MIN   '
          write(text1(4:6),121) qname(n)
          write(text2(4:6),121) qname(n)
121       format(a3)
          call maxmin(ni,nj,nk,qa(ib,jb,kb,n),nstat,rstat,kmin,kmax,text1,text2)
        enddo
        call maxmin2d(ni,nj,prate(ib,jb),nstat,rstat,'PRATMX','PRATMN')
      endif

        if(stat_tke.eq.1)then
          if( idoles .and. sgsmodel.eq.1 )then
            call maxmin(ni,nj,nk+1,tkea,nstat,rstat,kmin,kmax,'TKEMAX','TKEMIN')
          endif
          if( idopbl )then
            if( ipbl.eq.4 .or. ipbl.eq.5 )then
              call maxmin(ni,nj,nk,pbl3d(ibpbl,jbpbl,kbpbl,mynn_qke),nstat,rstat,kmin,kmax,'QKEMAX','QKEMIN')
            endif
            if( ipbl.eq.6 )then
              call maxmin(ni,nj,nk+1,pbl3d(ibpbl,jbpbl,kbpbl,myj_tke),nstat,rstat,kmin,kmax,'TKEMAX','TKEMIN')
            endif
          endif
        endif

        if(stat_km.eq.1) call maxmin(ni,nj,nk+1,kmh,nstat,rstat,kmin,kmax,'KMHMAX','KMHMIN')
      if( sgsmodel.ge.1 .or. ipbl.eq.2 )then
        if(stat_km.eq.1) call maxmin(ni,nj,nk+1,kmv,nstat,rstat,kmin,kmax,'KMVMAX','KMVMIN')
      endif
        if(stat_kh.eq.1) call maxmin(ni,nj,nk+1,khh,nstat,rstat,kmin,kmax,'KHHMAX','KHHMIN')
      if( sgsmodel.ge.1 .or. ipbl.eq.2 )then
        if(stat_kh.eq.1) call maxmin(ni,nj,nk+1,khv,nstat,rstat,kmin,kmax,'KHVMAX','KHVMIN')
      endif

    if( ipbl.eq.1 )then
    if( stat_kh.eq.1 .or. stat_km.eq.1 )then
        call maxmin(ni,nj,nk+1,xkzh,nstat,rstat,kmin,kmax,'XKZHMX','XKZHMN')
!!!        call maxmin(ni,nj,nk+1,xkzq,nstat,rstat,kmin,kmax,'XKZQMX','XKZQMN')
        call maxmin(ni,nj,nk+1,xkzm,nstat,rstat,kmin,kmax,'XKZMMX','XKZMMN')
    endif
    endif

    if( ipbl.eq.3 )then
    if( stat_kh.eq.1 .or. stat_km.eq.1 )then
        call maxmin(ni,nj,nk+1,xkzh,nstat,rstat,kmin,kmax,'DKTMAX','DKTMIN')
        call maxmin(ni,nj,nk+1,xkzm,nstat,rstat,kmin,kmax,'DKUMAX','DKUMIN')
    endif
    endif

      if(stat_div.eq.1)then
      IF(axisymm.eq.0)THEN
!$omp parallel do default(shared)  &
!$omp private(i,j,k)
        do k=1,nk
        do j=1,nj
        do i=1,ni
          dum5(i,j,k)=                                                     &
              0.5*( (rho0(i,j,k)+rho0(i+1,j,k))*ua(i+1,j,k)                &
                   -(rho0(i,j,k)+rho0(i-1,j,k))*ua(i  ,j,k) )*rdx*uh(i)    &
             +0.5*( (rho0(i,j,k)+rho0(i,j+1,k))*va(i,j+1,k)                &
                   -(rho0(i,j,k)+rho0(i,j-1,k))*va(i,j  ,k) )*rdy*vh(j)    &
             +0.5*( (rho0(i,j,k)+rho0(i,j,k+1))*wa(i,j,k+1)                &
                   -(rho0(i,j,k)+rho0(i,j,k-1))*wa(i,j,k  ) )*rdz*mh(i,j,k)
        enddo
        enddo
        enddo
      ELSE
!$omp parallel do default(shared)  &
!$omp private(i,j,k)
        do k=1,nk
        do j=1,nj
        do i=1,ni
          dum5(i,j,k)=                                                     &
              rho0(1,1,k)*( xf(i+1)*ua(i+1,j,k)                            &
                           -xf(i  )*ua(i  ,j,k) )*rdx*uh(i)*rxh(i)         &
             +0.5*( (rho0(i,j,k)+rho0(i,j,k+1))*wa(i,j,k+1)                &
                   -(rho0(i,j,k)+rho0(i,j,k-1))*wa(i,j,k  ) )*rdz*mh(i,j,k)
        enddo
        enddo
        enddo
      ENDIF
        call maxmin(ni,nj,nk,dum5,nstat,rstat,kmin,kmax,'DIVMAX','DIVMIN')
      endif

      IF(imoist.eq.1)THEN

        if(stat_rh.eq.1 .or. stat_the.eq.1)then
!$omp parallel do default(shared)  &
!$omp private(i,j,k,qvs)
          do k=1,nk
          do j=1,nj
          do i=1,ni
            qvs=rslf( prs(i,j,k) , (th0(i,j,k)+tha(i,j,k))*(pi0(i,j,k)+ppi(i,j,k)) )
            dum2(i,j,k)=qa(i,j,k,nqv)*(1.0+qvs*reps)    &
                       /(qvs*(1.0+qa(i,j,k,nqv)*reps))
          enddo
          enddo
          enddo
        endif

        if(stat_rh.eq.1)then
          call maxmin(ni,nj,nk,dum2,nstat,rstat,kmin,kmax,'RHMAX ','RHMIN ')
        endif

        if(iice.eq.1 .and. stat_rhi.eq.1)then
!$omp parallel do default(shared)  &
!$omp private(i,j,k,qvs)
          do k=1,nk
          do j=1,nj
          do i=1,ni
            qvs=rsif( prs(i,j,k) , (th0(i,j,k)+tha(i,j,k))*(pi0(i,j,k)+ppi(i,j,k)) )
            dum3(i,j,k)=qa(i,j,k,nqv)*(1.0+qvs*reps)    &
                       /(qvs*(1.0+qa(i,j,k,nqv)*reps))
          enddo
          enddo
          enddo
          call maxmin(ni,nj,nk,dum3,nstat,rstat,kmin,kmax,'RHIMAX','RHIMIN')
        endif

      ENDIF

        if(iptra.eq.1)then
          do n=1,npt
            text1='MXPT  '
            text2='MNPT  '
            if( n.le.9 )then
              write(text1(5:5),122) n
              write(text2(5:5),122) n
122           format(i1)
            elseif( n.le.99 )then
              write(text1(5:6),123) n
              write(text2(5:6),123) n
123           format(i2)
            else
              write(text1(4:6),124) n
              write(text2(4:6),124) n
124           format(i3)
            endif
            call maxmin(ni,nj,nk,pta(ib,jb,kb,n),nstat,rstat,kmin,kmax,text1,text2)
          enddo
        endif

      IF(imoist.eq.1)THEN

        if(stat_the.eq.1)then
          call calcthe(zh,pi0,th0,dum4,dum2,prs,ppi,tha,qa)
          call maxmin(ni,nj,nk,dum4,nstat,rstat,kmin,kmax,'THEMAX','THEMIN')
          call maxmin2d(ni,nj,dum4(ib,jb,1),nstat,rstat,'STHEMX','STHEMN')
        endif

        if(stat_cloud.eq.1)then
!$omp parallel do default(shared)  &
!$omp private(i,j,k)
          do k=1,nk
          do j=1,nj
          do i=1,ni
            dum1(i,j,k)=0.0
          enddo
          enddo
          enddo
          do n=1,numq
            if(cloudvar(n))then
!$omp parallel do default(shared)  &
!$omp private(i,j,k)
              do k=1,nk
              do j=1,nj
              do i=1,ni
                dum1(i,j,k)=dum1(i,j,k)+qa(i,j,k,n)
              enddo
              enddo
              enddo
            endif
          enddo
          call cloud(nstat,rstat,zh,dum1)
        endif
      ENDIF

      if(stat_sfcprs.eq.1)then
        call maxmin2d(ni,nj,prs(ib,jb,1),nstat,rstat,'SFPMAX','SFPMIN')
        do j=1,nj
        do i=1,ni
          dum1(i,j,1) = cgs1*prs(i,j,1)+cgs2*prs(i,j,2)+cgs3*prs(i,j,3)
        enddo
        enddo
        call maxmin2d(ni,nj,dum1(ib,jb,1),nstat,rstat,'PSFCMX','PSFCMN')
      endif

      if(stat_wsp.eq.1)then
!$omp parallel do default(shared)  &
!$omp private(i,j,k)
        do k=1,nk
        do j=1,nj
        do i=1,ni
          dum1(i,j,k)=sqrt( (umove+0.5*(ua(i,j,k)+ua(i+1,j,k)))**2     &
                           +(vmove+0.5*(va(i,j,k)+va(i,j+1,k)))**2 )
        enddo
        enddo
        enddo
        call maxmin(ni,nj,nk,dum1,nstat,rstat,kmin,kmax,'WSPMAX','WSPMIN')
        if( .not. terrain_flag )then
          nstat = nstat + 1
          rstat(nstat) = zh(1,1,kmax)
          nstat = nstat + 1
          rstat(nstat) = zh(1,1,kmin)
        endif
        call maxmin2d(ni,nj,dum1(ib,jb,1),nstat,rstat,'SWSPMX','SWSPMN')
      IF(bbc.eq.3)THEN
!$omp parallel do default(shared)  &
!$omp private(i,j)
        do j=1,nj
        do i=1,ni
          dum1(i,j,1)=sqrt( u10(i,j)**2 + v10(i,j)**2 )
        enddo
        enddo
        call maxmin2d(ni,nj,dum1(ib,jb,1),nstat,rstat,'10MWMX','10MWMN')
      ENDIF
      endif

      IF( bbc.eq.3 .and. sfcmodel.ge.1 )THEN
        call maxmin2d(ni,nj,hpbl(ibl,jbl),nstat,rstat,'HPBLMX','HPBLMN')
      ENDIF

      if(stat_cfl.eq.1) call calccfl(nstat,rstat,dt,acfl,uh,vh,mh,ua,va,wa)

      if(stat_cfl.eq.1.and.(sgsmodel.ge.1.or.ipbl.eq.2.or.horizturb.eq.1)) call calcksmax(nstat,rstat,dt,uh,vh,mf,kmh,kmv,khh,khv)

      if(stat_vort.eq.1) call vertvort(nstat,rstat,xh,xf,uf,vf,zh,zs,rgzu,rgzv,rds,sigma,rdsf,sigmaf,dum1,dum2,ua,va)

      if(stat_tmass.eq.1) call calcmass(nstat,rstat,ruh,rvh,rmh,rho)

!$omp parallel do default(shared)  &
!$omp private(i,j,k)
      do k=1,nk
      do j=1,nj
      do i=1,ni
        dum1(i,j,k)=0.0
        dum2(i,j,k)=0.0
        dum3(i,j,k)=0.0
      enddo
      enddo
      enddo
 
      IF(imoist.eq.1)THEN

!$omp parallel do default(shared)  &
!$omp private(i,j,k)
        do k=1,nk
        do j=1,nj
        do i=1,ni
          dum1(i,j,k)=qa(i,j,k,nqv)
        enddo
        enddo
        enddo

        call getqli(qa,dum2,dum3)

        if(stat_tmois.eq.1)then
          call totmois(nstat,rstat,qbudget(budrain),ruh,rvh,rmh,dum1,dum2,dum3,rho)
        endif

        if(stat_qmass.eq.1)then
          do n=1,numq
            IF( (n.eq.nqv) .or.                                 &
                (n.ge.nql1.and.n.le.nql2) .or.                  &
                (n.ge.nqs1.and.n.le.nqs2.and.iice.eq.1) )THEN
              text1='   MAS'
              write(text1(1:3),121) qname(n)
              call totq(nstat,rstat,ruh,rvh,rmh,qa(ib,jb,kb,n),rho,text1)
            ENDIF
          enddo
        endif

      ENDIF

        if(imoist.eq.1)then
          if(ptype.eq.1.or.ptype.eq.2)then
!$omp parallel do default(shared)  &
!$omp private(i,j,k)
            do k=1,nk
            do j=1,nj
            do i=1,ni
              dum4(i,j,k)=vq(i,j,k,3)
            enddo
            enddo
            enddo
          elseif(ptype.eq.6)then
!$omp parallel do default(shared)  &
!$omp private(i,j,k)
            do k=1,nk
            do j=1,nj
            do i=1,ni
              dum4(i,j,k)=vq(i,j,k,2)
            enddo
            enddo
            enddo
          else
!$omp parallel do default(shared)  &
!$omp private(i,j,k)
            do k=1,nk
            do j=1,nj
            do i=1,ni
              dum4(i,j,k)=0.0
            enddo
            enddo
            enddo
          endif
        else
!$omp parallel do default(shared)  &
!$omp private(i,j,k)
          do k=1,nk
          do j=1,nj
          do i=1,ni
            dum4(i,j,k)=0.0
          enddo
          enddo
          enddo
        endif
 
      if(stat_tenerg.eq.1)then
        call calcener(nstat,rstat,ruh,rvh,zh,rmh,pi0,th0,rho,ua,va,wa,ppi,tha,    &
                      dum1,dum2,dum3,dum4)
      endif

      if(stat_mo.eq.1)then
        call calcmoe(nstat,rstat,ruh,rvh,rmh,rho,ua,va,wa,dum1,dum2,dum3,dum4)
      endif

      if(stat_tmf.eq.1) call tmf(nstat,rstat,ruh,rvh,rho,wa)

!----------

      IF(imoist.eq.1 .and. stat_pcn.eq.1)THEN
      if(myid.eq.0)then
100     format(2x,a6,':',1x,e13.6)
        do n=1,nbudget
          write(6,100) budname(n),qbudget(n)
          nstat = nstat + 1
          rstat(nstat) = qbudget(n)
        enddo
      endif
      ENDIF

      IF(imoist.eq.1 .and. stat_qsrc.eq.1)THEN
      if(myid.eq.0)then
        do n=1,numq
          text1='as    '
          write(text1(3:5),121) qname(n)
          write(6,100) text1,asq(n)
          nstat = nstat + 1
          rstat(nstat) = asq(n)
        enddo
        do n=1,numq
          text1='bs    '
          write(text1(3:5),121) qname(n)
          write(6,100) text1,bsq(n)
          nstat = nstat + 1
          rstat(nstat) = bsq(n)
        enddo
      endif
      ENDIF

  ! LQG storm-centering state (autotrans.F)
  IF((automove.ne.0) .and. (myid.eq.0))then
    nstat = nstat + 1
    rstat(nstat) = X_kal(1,1)

    nstat = nstat + 1
    rstat(nstat) = X_kal(2,1)

    nstat = nstat + 1
    rstat(nstat) = X_kal(3,1)

    nstat = nstat + 1
    rstat(nstat) = X_kal(4,1)

    write(6,101) 'X_kal', X_kal(1,1), X_kal(2,1), X_kal(3,1), X_kal(4,1)

    nstat = nstat + 1
    rstat(nstat) = P_kal(1,1)

    nstat = nstat + 1
    rstat(nstat) = P_kal(1,2)

    nstat = nstat + 1
    rstat(nstat) = P_kal(1,3)

    nstat = nstat + 1
    rstat(nstat) = P_kal(1,4)

    nstat = nstat + 1
    rstat(nstat) = P_kal(2,1)

    nstat = nstat + 1
    rstat(nstat) = P_kal(2,2)

    nstat = nstat + 1
    rstat(nstat) = P_kal(2,3)

    nstat = nstat + 1
    rstat(nstat) = P_kal(2,4)

    nstat = nstat + 1
    rstat(nstat) = P_kal(3,1)

    nstat = nstat + 1
    rstat(nstat) = P_kal(3,2)

    nstat = nstat + 1
    rstat(nstat) = P_kal(3,3)

    nstat = nstat + 1
    rstat(nstat) = P_kal(3,4)

    nstat = nstat + 1
    rstat(nstat) = P_kal(4,1)

    nstat = nstat + 1
    rstat(nstat) = P_kal(4,2)

    nstat = nstat + 1
    rstat(nstat) = P_kal(4,3)

    nstat = nstat + 1
    rstat(nstat) = P_kal(4,4)

    write(6,101) 'P_kal', P_kal(1,1), P_kal(1,2), P_kal(1,3), P_kal(1,4)
    write(6,101) '     ', P_kal(2,1), P_kal(2,2), P_kal(2,3), P_kal(2,4)
    write(6,101) '     ', P_kal(3,1), P_kal(3,2), P_kal(3,3), P_kal(3,4)
    write(6,101) '     ', P_kal(4,1), P_kal(4,2), P_kal(4,3), P_kal(4,4)

    nstat = nstat + 1
    rstat(nstat) = X_lqg(1,1)

    nstat = nstat + 1
    rstat(nstat) = X_lqg(2,1)

    nstat = nstat + 1
    rstat(nstat) = X_lqg(3,1)

    nstat = nstat + 1
    rstat(nstat) = X_lqg(4,1)

    write(6,101) 'X_lqg', X_lqg(1,1), X_lqg(2,1), X_lqg(3,1), X_lqg(4,1)

101 format(a5,' : ',4(f24.12,1x))

  ENDIF

  myid0:  &
  IF(myid.eq.0)THEN

    if( nstat.ne.stat_out )then
      print *,'  nstat,stat_out = ',nstat,stat_out
      stop 12998
    endif

!-----------------------------------------------------------------------
!  writeitout:  GrADS format

  writingit:  &
  IF( writeit )THEN

    statformat:  &
    IF(output_format.eq.1)THEN

      if( stat_out.gt.0 )then
        ! write GrADS descriptor file:
        call write_statsctl(name_stat,desc_stat,unit_stat,nstatout)
      endif

      do i=1,maxstring
        string(i:i) = ' '
      enddo

      if( nconfig.eq.1 )then
        string = 'cm1out_stats.dat'
      else
        string = 'cm1out_stats.XX.dat'
        write(string(14:15),401) nconfig
      endif

401   format(i2.2)

      open(unit=60,file=string,form='unformatted',access='direct',   &
           recl=4*nstat,status='unknown')
#ifdef DP
      write(60,rec=nrec) (sngl(rstat(n)),n=1,nstat)
#else
      write(60,rec=nrec) (rstat(n),n=1,nstat)
#endif
      close(unit=60)

!-----------------------------------------------------------------------
!  writeitout:  netcdf format

#ifdef NETCDF
    ELSEIF(output_format.eq.2)THEN

      call writestat_nc(nrec,rtime,nstat,rstat,qname,budname,name_stat,desc_stat,unit_stat)

#endif

!-----------------------------------------------------------------------

    ENDIF  statformat

  ENDIF  writingit

  ENDIF  myid0

  ENDIF  dostats

      end subroutine statpack


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


      subroutine setup_stat_vars(name_stat,desc_stat,unit_stat,  &
                                 qname,qunit,budname)
      use input
      implicit none

      character(len=40), intent(inout), dimension(maxvars) :: name_stat,desc_stat,unit_stat
      character(len=3), intent(in), dimension(maxq) :: qname
      character(len=20), intent(in), dimension(maxq) :: qunit
      character(len=6), intent(in), dimension(maxq) :: budname

      integer :: n
      character(len=8) text1
      character(len=30) text2
      character(len=50) fname

!-----------------------------------------------------------------------
!        Define all the variables in a stats output file:

    stat_out = 0

      stat_out = stat_out+1
      name_stat(stat_out) = 'mtime'
      desc_stat(stat_out) = 'model time (seconds since beginning of simulation)'
      unit_stat(stat_out) = 's'

    if( adapt_dt.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'dt'
      desc_stat(stat_out) = 'average timestep dt'
      unit_stat(stat_out) = 's'
    endif

    if(stat_w.eq.1)then
      stat_out = stat_out+1
      name_stat(stat_out) = 'wmax'
      desc_stat(stat_out) = 'max vertical velocity'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'wmin'
      desc_stat(stat_out) = 'min vertical velocity'
      unit_stat(stat_out) = 'm/s'

    if( .not. terrain_flag )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'zwmax'
      desc_stat(stat_out) = 'level of max vertical velocity'
      unit_stat(stat_out) = 'm AGL'

      stat_out = stat_out+1
      name_stat(stat_out) = 'zwmin'
      desc_stat(stat_out) = 'level of min vertical velocity'
      unit_stat(stat_out) = 'm AGL'
    endif
    endif

    if( stat_wlevs.eq.1 .and. maxz.ge.10000.0 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'wmax500'
      desc_stat(stat_out) = 'max vertical velocity at 500 m AGL'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'wmin500'
      desc_stat(stat_out) = 'min vertical velocity at 500 m AGL'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'wmax1000'
      desc_stat(stat_out) = 'max vertical velocity at 1000 m AGL'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'wmin1000'
      desc_stat(stat_out) = 'min vertical velocity at 1000 m AGL'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'wmax2500'
      desc_stat(stat_out) = 'max vertical velocity at 2500 m AGL'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'wmin2500'
      desc_stat(stat_out) = 'min vertical velocity at 2500 m AGL'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'wmax5000'
      desc_stat(stat_out) = 'max vertical velocity at 5000 m AGL'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'wmin5000'
      desc_stat(stat_out) = 'min vertical velocity at 5000 m AGL'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'wmax10k'
      desc_stat(stat_out) = 'max vertical velocity at 10 km AGL'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'wmin10k'
      desc_stat(stat_out) = 'min vertical velocity at 10 km AGL'
      unit_stat(stat_out) = 'm/s'
    endif

    if(stat_u.eq.1)then
      stat_out = stat_out+1
      name_stat(stat_out) = 'umax'
      desc_stat(stat_out) = 'max u velocity (grid-rel)'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'umin'
      desc_stat(stat_out) = 'min u velocity (grid-rel)'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'sumax'
      desc_stat(stat_out) = 'max u velocity at lowst mod lev (grid-rel)'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'sumin'
      desc_stat(stat_out) = 'min u velocity at lowst mod lev (grid-rel)'
      unit_stat(stat_out) = 'm/s'
    endif

    if(stat_v.eq.1)then
      stat_out = stat_out+1
      name_stat(stat_out) = 'vmax'
      desc_stat(stat_out) = 'max v velocity (grid-rel)'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'vmin'
      desc_stat(stat_out) = 'min v velocity (grid-rel)'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'svmax'
      desc_stat(stat_out) = 'max v velocity at lowst mod lev (grid-rel)'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'svmin'
      desc_stat(stat_out) = 'min v velocity at lowst mod lev (grid-rel)'
      unit_stat(stat_out) = 'm/s'
    endif

    if( stat_rmw.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'rmw'
      desc_stat(stat_out) = 'radius of maximum horizontal wind speed'
      unit_stat(stat_out) = 'm'

      stat_out = stat_out+1
      name_stat(stat_out) = 'zmw'
      desc_stat(stat_out) = 'height of maximum horizontal wind speed'
      unit_stat(stat_out) = 'm'
    endif

    if( stat_pipert.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'ppimax'
      desc_stat(stat_out) = 'max nondimensional pressure perturbation'
      unit_stat(stat_out) = 'nondimensional'

      stat_out = stat_out+1
      name_stat(stat_out) = 'ppimin'
      desc_stat(stat_out) = 'min nondimensional pressure perturbation'
      unit_stat(stat_out) = 'nondimensional'
    endif

    if( stat_prspert.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'ppmax'
      desc_stat(stat_out) = 'max pressure perturbation'
      unit_stat(stat_out) = 'Pa'

      stat_out = stat_out+1
      name_stat(stat_out) = 'ppmin'
      desc_stat(stat_out) = 'min pressure perturbation'
      unit_stat(stat_out) = 'Pa'
    endif

    if( stat_thpert.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'thpmax'
      desc_stat(stat_out) = 'max potential temperature perturbation'
      unit_stat(stat_out) = 'K'

      stat_out = stat_out+1
      name_stat(stat_out) = 'thpmin'
      desc_stat(stat_out) = 'min potential temperature perturbation'
      unit_stat(stat_out) = 'K'

      stat_out = stat_out+1
      name_stat(stat_out) = 'sthpmax'
      desc_stat(stat_out) = 'max pot. temp. pert. at lowest model level'
      unit_stat(stat_out) = 'K'

      stat_out = stat_out+1
      name_stat(stat_out) = 'sthpmin'
      desc_stat(stat_out) = 'min pot. temp. pert. at lowest model level'
      unit_stat(stat_out) = 'K'
    endif

    if( stat_q.eq.1 )then
      do n=1,numq
        text1='max     '
        text2='max                           '
        write(text1(4:6),156) qname(n)
        write(text2(5:7),156) qname(n)

        stat_out = stat_out+1
        name_stat(stat_out) = text1
        desc_stat(stat_out) = text2
        unit_stat(stat_out) = qunit(n)

        text1='min     '
        text2='min                           '
        write(text1(4:6),156) qname(n)
        write(text2(5:7),156) qname(n)

        stat_out = stat_out+1
        name_stat(stat_out) = text1
        desc_stat(stat_out) = text2
        unit_stat(stat_out) = qunit(n)
      enddo

      stat_out = stat_out+1
      name_stat(stat_out) = 'pratemax'
      desc_stat(stat_out) = 'maximum surface precipitation rate'
      unit_stat(stat_out) = 'kg/m2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'pratemin'
      desc_stat(stat_out) = 'minimum surface precipitation rate'
      unit_stat(stat_out) = 'kg/m2/s'

    endif

  IF(stat_tke.eq.1)THEN
    if( idoles .and. sgsmodel.eq.1 )then

      stat_out = stat_out+1
      name_stat(stat_out) = 'tkemax'
      desc_stat(stat_out) = 'max subgrid tke'
      unit_stat(stat_out) = 'm^2/s^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'tkemin'
      desc_stat(stat_out) = 'min subgrid tke'
      unit_stat(stat_out) = 'm^2/s^2'

    endif
    if( idopbl )then
    if( ipbl.eq.4 .or. ipbl.eq.5 )then

      stat_out = stat_out+1
      name_stat(stat_out) = 'qkemax'
      desc_stat(stat_out) = 'max qke'
      unit_stat(stat_out) = 'm^2/s^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'qkemin'
      desc_stat(stat_out) = 'min qke'
      unit_stat(stat_out) = 'm^2/s^2'

    endif
    if( ipbl.eq.6 )then

      stat_out = stat_out+1
      name_stat(stat_out) = 'tkemax'
      desc_stat(stat_out) = 'max tke'
      unit_stat(stat_out) = 'm^2/s^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'tkemin'
      desc_stat(stat_out) = 'min tke'
      unit_stat(stat_out) = 'm^2/s^2'

    endif
    endif
  ENDIF

    if( stat_km.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'kmhmax'
      desc_stat(stat_out) = 'max horiz eddy viscosity for momentum'
      unit_stat(stat_out) = 'm^2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'kmhmin'
      desc_stat(stat_out) = 'min horiz eddy viscosity for momentum'
      unit_stat(stat_out) = 'm^2/s'

    if( sgsmodel.ge.1 .or. ipbl.eq.2 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'kmvmax'
      desc_stat(stat_out) = 'max vert eddy viscosity for momentum'
      unit_stat(stat_out) = 'm^2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'kmvmin'
      desc_stat(stat_out) = 'min vert eddy viscosity for momentum'
      unit_stat(stat_out) = 'm^2/s'
    endif
    endif

    if( stat_kh.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'khhmax'
      desc_stat(stat_out) = 'max horiz eddy diffusivity for scalars'
      unit_stat(stat_out) = 'm^2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'khhmin'
      desc_stat(stat_out) = 'min horiz eddy diffusivity for scalars'
      unit_stat(stat_out) = 'm^2/s'

    if( sgsmodel.ge.1 .or. ipbl.eq.2 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'khvmax'
      desc_stat(stat_out) = 'max vert eddy diffusivity for scalars'
      unit_stat(stat_out) = 'm^2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'khvmin'
      desc_stat(stat_out) = 'min vert eddy diffusivity for scalars'
      unit_stat(stat_out) = 'm^2/s'
    endif
    endif

    if( ipbl.eq.1 )then
    if( stat_kh.eq.1 .or. stat_km.eq.1 )then
      !--------
      stat_out = stat_out+1
      name_stat(stat_out) = 'xkzhmax'
      desc_stat(stat_out) = 'max eddy diffusivity for heat (from YSU)'
      unit_stat(stat_out) = 'm^2/s'
      stat_out = stat_out+1
      name_stat(stat_out) = 'xkzhmin'
      desc_stat(stat_out) = 'min eddy diffusivity for heat (from YSU)'
      unit_stat(stat_out) = 'm^2/s'
      !--------
!      stat_out = stat_out+1
!      name_stat(stat_out) = 'xkzqmax'
!      desc_stat(stat_out) = 'max eddy diffusivity for moisture (from YSU)'
!      unit_stat(stat_out) = 'm^2/s'
!      stat_out = stat_out+1
!      name_stat(stat_out) = 'xkzqmin'
!      desc_stat(stat_out) = 'min eddy diffusivity for moisture (from YSU)'
!      unit_stat(stat_out) = 'm^2/s'
      !--------
      stat_out = stat_out+1
      name_stat(stat_out) = 'xkzmmax'
      desc_stat(stat_out) = 'max eddy viscosity (from YSU)'
      unit_stat(stat_out) = 'm^2/s'
      stat_out = stat_out+1
      name_stat(stat_out) = 'xkzmmin'
      desc_stat(stat_out) = 'min eddy viscosity (from YSU)'
      unit_stat(stat_out) = 'm^2/s'
      !--------
    endif
    endif

    if( ipbl.eq.3 )then
    if( stat_kh.eq.1 .or. stat_km.eq.1 )then
      !--------
      stat_out = stat_out+1
      name_stat(stat_out) = 'dktmax'
      desc_stat(stat_out) = 'max thermal diffusivity (from GFSEDMF)'
      unit_stat(stat_out) = 'm^2/s'
      stat_out = stat_out+1
      name_stat(stat_out) = 'dktmin'
      desc_stat(stat_out) = 'min thermal diffusivity (from GFSEDMF)'
      unit_stat(stat_out) = 'm^2/s'
      !--------
      stat_out = stat_out+1
      name_stat(stat_out) = 'dkumax'
      desc_stat(stat_out) = 'max momentum diffusivity (from GFSEDMF)'
      unit_stat(stat_out) = 'm^2/s'
      stat_out = stat_out+1
      name_stat(stat_out) = 'dkumin'
      desc_stat(stat_out) = 'min momentum diffusivity (from GFSEDMF)'
      unit_stat(stat_out) = 'm^2/s'
      !--------
    endif
    endif

    if( stat_div.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'divmax'
      desc_stat(stat_out) = 'max 3d divergence'
      unit_stat(stat_out) = '1/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'divmin'
      desc_stat(stat_out) = 'min 3d divergence'
      unit_stat(stat_out) = '1/s'
    endif

    if( stat_rh.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'rhmax'
      desc_stat(stat_out) = 'max relative humidity wrt liquid'
      unit_stat(stat_out) = 'nondimensional'

      stat_out = stat_out+1
      name_stat(stat_out) = 'rhmin'
      desc_stat(stat_out) = 'min relative humidity wrt liquid'
      unit_stat(stat_out) = 'nondimensional'
    endif

    if( stat_rhi.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'rhimax'
      desc_stat(stat_out) = 'min relative humidity wrt ice'
      unit_stat(stat_out) = 'nondimensional'

      stat_out = stat_out+1
      name_stat(stat_out) = 'rhimin'
      desc_stat(stat_out) = 'min relative humidity wrt ice'
      unit_stat(stat_out) = 'nondimensional'
    endif

    if( iptra.eq.1 )then
      do n=1,npt
        text1='maxpt   '
        text2='max pt                        '
        if( n.le.9 )then
          write(text1(6:6),157) n
          write(text2(7:7),157) n
        elseif( n.le.99 )then
          write(text1(6:7),257) n
          write(text2(7:8),257) n
        else
          write(text1(6:8),258) n
          write(text2(7:9),258) n
        endif

        stat_out = stat_out+1
        name_stat(stat_out) = text1
        desc_stat(stat_out) = text2
        unit_stat(stat_out) = 'kg/kg'

        text1='minpt   '
        text2='min pt                        '
        if( n.le.9 )then
          write(text1(6:6),157) n
          write(text2(7:7),157) n
        elseif( n.le.99 )then
          write(text1(6:7),257) n
          write(text2(7:8),257) n
        else
          write(text1(6:8),258) n
          write(text2(7:9),258) n
        endif
157     format(i1)
257     format(i2)
258     format(i3)

        stat_out = stat_out+1
        name_stat(stat_out) = text1
        desc_stat(stat_out) = text2
        unit_stat(stat_out) = 'kg/kg'
      enddo
    endif

    if( stat_the.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'themax'
      desc_stat(stat_out) = 'max theta-e below 10 km'
      unit_stat(stat_out) = 'K'

      stat_out = stat_out+1
      name_stat(stat_out) = 'themin'
      desc_stat(stat_out) = 'min theta-e below 10 km'
      unit_stat(stat_out) = 'K'

      stat_out = stat_out+1
      name_stat(stat_out) = 'sthemax'
      desc_stat(stat_out) = 'max theta-e at lowest model level'
      unit_stat(stat_out) = 'K'

      stat_out = stat_out+1
      name_stat(stat_out) = 'sthemin'
      desc_stat(stat_out) = 'min theta-e at lowest model level'
      unit_stat(stat_out) = 'K'
    endif

    if( stat_cloud.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'qctop'
      desc_stat(stat_out) = 'max cloud top height'
      unit_stat(stat_out) = 'm'

      stat_out = stat_out+1
      name_stat(stat_out) = 'qcbot'
      desc_stat(stat_out) = 'min cloud base height'
      unit_stat(stat_out) = 'm'
    endif

    if( stat_sfcprs.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'sprsmax'
      desc_stat(stat_out) = 'max pressure at lowest model level'
      unit_stat(stat_out) = 'Pa'

      stat_out = stat_out+1
      name_stat(stat_out) = 'sprsmin'
      desc_stat(stat_out) = 'min pressure at lowest model level'
      unit_stat(stat_out) = 'Pa'

      stat_out = stat_out+1
      name_stat(stat_out) = 'psfcmax'
      desc_stat(stat_out) = 'max pressure at surface'
      unit_stat(stat_out) = 'Pa'

      stat_out = stat_out+1
      name_stat(stat_out) = 'psfcmin'
      desc_stat(stat_out) = 'min pressure at surface'
      unit_stat(stat_out) = 'Pa'
    endif

    if( stat_wsp.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'wspmax'
      desc_stat(stat_out) = 'max grid-rel horiz wind speed'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'wspmin'
      desc_stat(stat_out) = 'min grid-rel horiz wind speed'
      unit_stat(stat_out) = 'm/s'

    if( .not. terrain_flag )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'zwspmax'
      desc_stat(stat_out) = 'level of max grid-rel horiz wind speed'
      unit_stat(stat_out) = 'm AGL'

      stat_out = stat_out+1
      name_stat(stat_out) = 'zwspmin'
      desc_stat(stat_out) = 'level of min grid-rel horiz wind speed'
      unit_stat(stat_out) = 'm AGL'
    endif

      stat_out = stat_out+1
      name_stat(stat_out) = 'swspmax'
      desc_stat(stat_out) = 'max grid-rel horiz wind speed at l.m.l.'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'swspmin'
      desc_stat(stat_out) = 'min grid-rel horiz wind speed at l.m.l.'
      unit_stat(stat_out) = 'm/s'

      IF(bbc.eq.3)THEN
      if( imove.ne.1 )then
        stat_out = stat_out+1
        name_stat(stat_out) = 'wsp10max'
        desc_stat(stat_out) = 'max horiz wind speed at 10m AGL'
        unit_stat(stat_out) = 'm/s'

        stat_out = stat_out+1
        name_stat(stat_out) = 'wsp10min'
        desc_stat(stat_out) = 'min horiz wind speed at 10m AGL'
        unit_stat(stat_out) = 'm/s'
      else
        stat_out = stat_out+1
        name_stat(stat_out) = 'wsp10max'
        desc_stat(stat_out) = 'max ground-rel. horiz wind speed at 10m AGL'
        unit_stat(stat_out) = 'm/s'

        stat_out = stat_out+1
        name_stat(stat_out) = 'wsp10min'
        desc_stat(stat_out) = 'min ground-rel. horiz wind speed at 10m AGL'
        unit_stat(stat_out) = 'm/s'
      endif
      ENDIF
    endif

    IF( bbc.eq.3 .and. sfcmodel.ge.1 )THEN
        stat_out = stat_out+1
        name_stat(stat_out) = 'hpblmax'
        desc_stat(stat_out) = 'max diagnosed pbl depth'
        unit_stat(stat_out) = 'm'

        stat_out = stat_out+1
        name_stat(stat_out) = 'hpblmin'
        desc_stat(stat_out) = 'min diagnosed pbl depth'
        unit_stat(stat_out) = 'm'
    ENDIF

    if( stat_cfl.eq.1 )then

      IF( adapt_dt.eq.1 )THEN
        stat_out = stat_out+1
        name_stat(stat_out) = 'cflmax'
        desc_stat(stat_out) = 'max Courant number (average)'
        unit_stat(stat_out) = 'nondimensional'
      ELSE
        stat_out = stat_out+1
        name_stat(stat_out) = 'cflmax'
        desc_stat(stat_out) = 'max Courant number'
        unit_stat(stat_out) = 'nondimensional'
      ENDIF

      IF( sgsmodel.ge.1 .or. ipbl.eq.2 .or. horizturb.eq.1 )THEN
        stat_out = stat_out+1
        name_stat(stat_out) = 'kshmax'
        desc_stat(stat_out) = 'max horiz K stability factor'
        unit_stat(stat_out) = 'nondimensional'

        stat_out = stat_out+1
        name_stat(stat_out) = 'ksvmax'
        desc_stat(stat_out) = 'max vert K stability factor'
        unit_stat(stat_out) = 'nondimensional'
      ENDIF

    endif

    if( stat_vort.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'vortsfc'
      desc_stat(stat_out) = 'max vert vorticity at lowest model level'
      unit_stat(stat_out) = '1/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'vort1km'
      desc_stat(stat_out) = 'max vert vorticity at 1 km AGL'
      unit_stat(stat_out) = '1/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'vort2km'
      desc_stat(stat_out) = 'max vert vorticity at 2 km AGL'
      unit_stat(stat_out) = '1/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'vort3km'
      desc_stat(stat_out) = 'max vert vorticity at 3 km AGL'
      unit_stat(stat_out) = '1/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'vort4km'
      desc_stat(stat_out) = 'max vert vorticity at 4 km AGL'
      unit_stat(stat_out) = '1/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'vort5km'
      desc_stat(stat_out) = 'max vert vorticity at 5 km AGL'
      unit_stat(stat_out) = '1/s'
    endif

    if( stat_tmass.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'tmass'
      desc_stat(stat_out) = 'total mass of dry air'
      unit_stat(stat_out) = 'kg'
    endif

    if( stat_tmois.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'tmois'
      desc_stat(stat_out) = 'total mass of moisture'
      unit_stat(stat_out) = 'kg'
    endif

    if(stat_qmass  .eq.1)then
      do n=1,numq
        IF( (n.eq.nqv) .or.                                 &
            (n.ge.nql1.and.n.le.nql2) .or.                  &
            (n.ge.nqs1.and.n.le.nqs2.and.iice.eq.1) )THEN
          text1='mass    '
          text2='total mass of                 '
          write(text1( 5: 7),156) qname(n)
          write(text2(15:17),156) qname(n)

          stat_out = stat_out+1
          name_stat(stat_out) = text1
          desc_stat(stat_out) = text2
          unit_stat(stat_out) = 'kg'
        ENDIF
      enddo
    endif

    if( stat_tenerg.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'ek'
      desc_stat(stat_out) = 'total kinetic energy'
      unit_stat(stat_out) = 'kg m^2/s^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'ei'
      desc_stat(stat_out) = 'total internal energy'
      unit_stat(stat_out) = 'kg m^2/s^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'ep'
      desc_stat(stat_out) = 'total potential energy'
      unit_stat(stat_out) = 'kg m^2/s^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'le'
      desc_stat(stat_out) = 'total latent energy'
      unit_stat(stat_out) = 'kg m^2/s^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'et'
      desc_stat(stat_out) = 'total energy'
      unit_stat(stat_out) = 'kg m^2/s^2'
    endif

    if( stat_mo.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'tmu'
      desc_stat(stat_out) = 'total E-W momentum'
      unit_stat(stat_out) = 'kg m/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'tmv'
      desc_stat(stat_out) = 'total N-S momentum'
      unit_stat(stat_out) = 'kg m/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'tmw'
      desc_stat(stat_out) = 'total vertical momentum'
      unit_stat(stat_out) = 'kg m/s'
    endif

    if( stat_tmf.eq.1 )then
      stat_out = stat_out+1
      name_stat(stat_out) = 'tmfu'
      desc_stat(stat_out) = 'total upward dry-air mass flux'
      unit_stat(stat_out) = 'kg m/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'tmfd'
      desc_stat(stat_out) = 'total downward dry-air mass flux'
      unit_stat(stat_out) = 'kg m/s'
    endif

    if(stat_pcn    .eq.1)then
      do n=1,nbudget
        text1='        '
        text2='                              '
        write(text1(1:6),158) budname(n)
        write(text2(1:6),158) budname(n)
158     format(a6)

        stat_out = stat_out+1
        name_stat(stat_out) = text1
        desc_stat(stat_out) = text2
        unit_stat(stat_out) = 'unk '
      enddo
    endif

    if(stat_qsrc   .eq.1)then
      do n=1,numq
        text1='as      '
        text2='artificial source of          '
        write(text1( 3: 5),156) qname(n)
        write(text2(22:24),156) qname(n)

        stat_out = stat_out+1
        name_stat(stat_out) = text1
        desc_stat(stat_out) = text2
        unit_stat(stat_out) = 'kg'
      enddo

      do n=1,numq
        text1='bs      '
        text2='bndry source/sink of          '
        write(text1( 3: 5),156) qname(n)
        write(text2(22:24),156) qname(n)

        stat_out = stat_out+1
        name_stat(stat_out) = text1
        desc_stat(stat_out) = text2
        unit_stat(stat_out) = 'kg'
      enddo
    endif

    ! LQG storm-centering state (autotrans.F)
    if(automove.ne.0)then
      stat_out = stat_out+1
      name_stat(stat_out) = 'X_kal11'
      desc_stat(stat_out) = 'Kalman filter object estimated x location'
      unit_stat(stat_out) = 'm'

      stat_out = stat_out+1
      name_stat(stat_out) = 'X_kal21'
      desc_stat(stat_out) = 'Kalman filter object estimated y location'
      unit_stat(stat_out) = 'm'

      stat_out = stat_out+1
      name_stat(stat_out) = 'X_kal31'
      desc_stat(stat_out) = 'Kalman filter object estimated u velocity'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'X_kal41'
      desc_stat(stat_out) = 'Kalman filter object estimated v velocity'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal11'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 11'
      unit_stat(stat_out) = 'm^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal12'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 12'
      unit_stat(stat_out) = 'm^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal13'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 13'
      unit_stat(stat_out) = 'm^2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal14'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 14'
      unit_stat(stat_out) = 'm^2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal21'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 21'
      unit_stat(stat_out) = 'm^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal22'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 22'
      unit_stat(stat_out) = 'm^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal23'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 23'
      unit_stat(stat_out) = 'm^2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal24'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 24'
      unit_stat(stat_out) = 'm^2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal31'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 31'
      unit_stat(stat_out) = 'm^2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal32'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 32'
      unit_stat(stat_out) = 'm^2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal33'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 33'
      unit_stat(stat_out) = 'm^2/s^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal34'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 34'
      unit_stat(stat_out) = 'm^2/s^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal41'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 41'
      unit_stat(stat_out) = 'm^2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal42'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 42'
      unit_stat(stat_out) = 'm^2/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal43'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 43'
      unit_stat(stat_out) = 'm^2/s^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'P_kal44'
      desc_stat(stat_out) = 'Kalman filter covariance matrix P position 44'
      unit_stat(stat_out) = 'm^2/s^2'

      stat_out = stat_out+1
      name_stat(stat_out) = 'X_lqg11'
      desc_stat(stat_out) = 'Inertial Frame x location'
      unit_stat(stat_out) = 'm'

      stat_out = stat_out+1
      name_stat(stat_out) = 'X_lqg21'
      desc_stat(stat_out) = 'Inertial Frame y location'
      unit_stat(stat_out) = 'm'

      stat_out = stat_out+1
      name_stat(stat_out) = 'X_lqg31'
      desc_stat(stat_out) = 'Inertial Frame u velocity'
      unit_stat(stat_out) = 'm/s'

      stat_out = stat_out+1
      name_stat(stat_out) = 'X_lqg41'
      desc_stat(stat_out) = 'Inertial Frame v velocity'
      unit_stat(stat_out) = 'm/s'

    endif

156   format(a3)

!-----------------------------------------------------------------------

      end subroutine setup_stat_vars


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


      subroutine write_statsctl(name_stat,desc_stat,unit_stat,nstatout)

      use input, only : myid,maxstring,string,nconfig,dowr,outfile,cm1version,maxvars,stat_out
      use constants , only : grads_undef

      implicit none

      !---------------------------------------------------------------
      ! This subroutine writes the GrADS descriptor file for stats
      !---------------------------------------------------------------

      character(len=40), intent(in), dimension(maxvars) :: name_stat,desc_stat,unit_stat
      integer, intent(in) :: nstatout

      integer :: i,n,nn
      character(len=16) :: a16

    idcheck:  &
    IF( myid.eq.0 )THEN

      do i=1,maxstring
        string(i:i) = ' '
      enddo

      if( nconfig.eq.1 )then
        string = 'cm1out_stats.ctl'
      else
        string = 'cm1out_stats.XX.ctl'
        write(string(14:15),401) nconfig
      endif

      if(dowr) write(outfile,*) string
      open(unit=50,file=string,status='unknown')

      if( nconfig.eq.1 )then
        string = 'cm1out_stats.dat'
      else
        string = 'cm1out_stats.XX.dat'
        write(string(14:15),401) nconfig
      endif

401   format(i2.2)

      write(50,301) string
      write(50,302) trim(cm1version)
      write(50,303) grads_undef
      write(50,304)
      write(50,305)
      write(50,306)
      write(50,307) nstatout
      write(50,308) stat_out

      DO n = 1 , stat_out
        a16 = '                '
        nn = len(trim(unit_stat(n)))
        write(a16(2:15),214) unit_stat(n)
        write(a16(1:1),201 )       '('
        write(a16(nn+2:nn+2),201 ) ')'
        write(50,309) name_stat(n),desc_stat(n),a16
      ENDDO

      write(50,310)

      close(unit=50)

    ENDIF  idcheck

201   format(a1)
214   format(a14)

156   format(a3)
301   format('dset ^',a)
302   format('title CM1 stats output, using version ',a,'; time is generic, see variable mtime for actual times')
303   format('undef ',f10.1)
304   format('xdef 1 linear 0 1')
305   format('ydef 1 linear 0 1')
306   format('zdef 1 linear 0 1')
307   format('tdef ',i10,' linear 00:00Z01JAN0001 1YR')
308   format('vars ',i6)
309   format(a12,' 1 99 ',a40,1x,a16)
310   format('endvars')

      end subroutine write_statsctl


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


      subroutine getqli(q,ql,qi)

      use input, only : ib,ie,jb,je,kb,ke,ibm,iem,jbm,jem,kbm,kem,numq,ni,nj,nk,  &
                        nql1,nql2,nqs1,nqs2,iice,                                 &
                        timestats,mytime,time_misc

      implicit none

      real, dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: q
      real, dimension(ib:ie,jb:je,kb:ke) :: ql,qi

      integer :: i,j,k,n

!$omp parallel do default(shared)  &
!$omp private(i,j,k,n)
    DO k=1,nk

      do j=1,nj
      do i=1,ni
        ql(i,j,k)=0.0
        qi(i,j,k)=0.0
      enddo
      enddo

    IF( nql1.gt.0 )THEN
      do n=nql1,nql2
        do j=1,nj
        do i=1,ni
          ql(i,j,k)=ql(i,j,k)+q(i,j,k,n)
        enddo
        enddo
      enddo
    ENDIF

      IF(iice.eq.1)THEN
        do n=nqs1,nqs2
          do j=1,nj
          do i=1,ni
            qi(i,j,k)=qi(i,j,k)+q(i,j,k,n)
          enddo
          enddo
        enddo
      ENDIF

    ENDDO

      if(timestats.ge.1) time_misc=time_misc+mytime()

      end subroutine getqli


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


      subroutine calcthe(zh,pi0,th0,the,rh,prs,ppi,tha,qa)

      use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,        &
                        ibm,iem,jbm,jem,kbm,kem,numq,nqv,  &
                        timestats,mytime,time_stat
      use constants, only : p00,rd,rv,cp,reps

      implicit none

      real, dimension(ib:ie,jb:je,kb:ke) :: zh,pi0,th0
      real, dimension(ib:ie,jb:je,kb:ke) :: the,rh,prs,ppi,tha
      real, dimension(ib:ie,jb:je,kb:ke,numq) :: qa

      integer i,j,k,n
      real tx,cpm
      real, parameter :: l0 = 2.555e6

! Reference:  Bryan, 2008, MWR, p. 5239

!$omp parallel do default(shared)  &
!$omp private(i,j,k,n,tx,cpm)
      do j=1,nj
      do k=1,nk
      do i=1,ni
        if(zh(i,j,k).le.10000.)then
          tx=(th0(i,j,k)+tha(i,j,k))*(pi0(i,j,k)+ppi(i,j,k))
          cpm=cp
          the(i,j,k)=tx                                              &
            *((p00*(1.0+qa(i,j,k,nqv)*reps)/prs(i,j,k))**(rd/cpm))   &
            *(rh(i,j,k)**(-qa(i,j,k,nqv)*rv/cpm))                    &
            *exp(l0*qa(i,j,k,nqv)/(cpm*tx))
        else
          the(i,j,k)=the(i,j,k-1)
        endif
      enddo
      enddo
      enddo

      if(timestats.ge.1) time_stat=time_stat+mytime()

      end subroutine calcthe


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


      subroutine cloud(nstat,rstat,zh,qci)

      use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,maxz,  &
                        timestats,mytime,time_stat,stat_out,myid
      use constants, only : clwsat
#ifdef MPI
      use mpi
#endif
      implicit none
 
      integer nstat
      real, dimension(stat_out) :: rstat
      real, dimension(ib:ie,jb:je,kb:ke) :: zh
      real, dimension(ib:ie,jb:je,kb:ke) :: qci

      integer :: i,j,k,ierr
      real qcbot(nk),qctop(nk),bot,top,var

!$omp parallel do default(shared)  &
!$omp private(k)
      do k=1,nk
        qcbot(k)=maxz
        qctop(k)=0.0
      enddo

!$omp parallel do default(shared)  &
!$omp private(i,j,k)
      do k=1,nk
        do j=1,nj
        do i=1,ni
          if(qci(i,j,k).ge.clwsat)then
            qctop(k)=max(qctop(k),zh(i,j,k))
            qcbot(k)=min(qcbot(k),zh(i,j,k))
          endif
        enddo
        enddo
      enddo

      top=0.0
      do k=1,nk
        top=max(top,qctop(k))
      enddo

      bot=maxz
      do k=1,nk
        bot=min(bot,qcbot(k))
      enddo

#ifdef MPI
      call MPI_REDUCE(bot,var,1,MPI_REAL,MPI_MIN,0,MPI_COMM_WORLD,ierr)
      bot=var
      call MPI_REDUCE(top,var,1,MPI_REAL,MPI_MAX,0,MPI_COMM_WORLD,ierr)
      top=var
      if(myid.eq.0)then
#endif

      if(bot.eq.maxz) bot=0.0

      write(6,100) 'QCTOP ',top,1,1,1,   &
                   'QCBOT ',bot,1,1,1
100   format(2x,a6,':',1x,f13.6,i5,i5,i5,   &
             4x,a6,':',1x,f13.6,i5,i5,i5)
 
      nstat = nstat + 1
      rstat(nstat) = top
      nstat = nstat + 1
      rstat(nstat) = bot

#ifdef MPI
      endif
#endif

      if(timestats.ge.1) time_stat=time_stat+mytime()
 
      end subroutine cloud


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
 
 
      subroutine vertvort(nstat,rstat,xh,xf,uf,vf,zh,zs,rgzu,rgzv,rds,sigma,rdsf,sigmaf,dum1,dum2,ua,va)

      use input, only : ib,ie,jb,je,kb,ke,itb,ite,jtb,jte,ktb,kte,ni,nj,nk,  &
                        cgs1,cgs2,cgs3,cgt1,cgt2,cgt3,terrain_flag,          &
                        ibw,ibe,ibs,ibn,rdx,rdy,zt,                          &
                        timestats,mytime,time_stat,axisymm,myid,stat_out
#ifdef MPI
      use mpi
#endif

      implicit none
 
      integer nstat
      real, dimension(stat_out) :: rstat
      real, dimension(ib:ie) :: xh
      real, dimension(ib:ie+1) :: xf,uf
      real, dimension(jb:je+1) :: vf
      real, dimension(ib:ie,jb:je,kb:ke) :: zh
      real, intent(in), dimension(ib:ie,jb:je) :: zs
      real, intent(in), dimension(itb:ite,jtb:jte) :: rgzu,rgzv
      real, intent(in), dimension(kb:ke) :: rds,sigma
      real, intent(in), dimension(kb:ke+1) :: rdsf,sigmaf
      real, dimension(ib:ie,jb:je,kb:ke) :: dum1,dum2
      real, dimension(ib:ie+1,jb:je,kb:ke) :: ua
      real, dimension(ib:ie,jb:je+1,kb:ke) :: va

      integer :: i,j,k,n,n1km,n2km,n3km,n4km,n5km,ierr
      real :: vort,vmax,var
      real :: r1,r2
      character(len=6) :: text

!-----
!  note:  does not account for terrain

      n1km=nk+1
      n2km=nk+1
      n3km=nk+1
      n4km=nk+1
      n5km=nk+1

      do k=nk,1,-1
        if(zh(1,1,k).ge.1000.0) n1km=k
        if(zh(1,1,k).ge.2000.0) n2km=k
        if(zh(1,1,k).ge.3000.0) n3km=k
        if(zh(1,1,k).ge.4000.0) n4km=k
        if(zh(1,1,k).ge.5000.0) n5km=k
      enddo

      IF(terrain_flag)THEN
        ! dum1 stores u at w-pts:
        ! dum2 stores v at w-pts:
!$omp parallel do default(shared)   &
!$omp private(i,j,k,r1,r2)
        do j=0,nj+2
          ! lowest model level:
          do i=0,ni+2
            dum1(i,j,1) = cgs1*ua(i,j,1)+cgs2*ua(i,j,2)+cgs3*ua(i,j,3)
            dum2(i,j,1) = cgs1*va(i,j,1)+cgs2*va(i,j,2)+cgs3*va(i,j,3)
          enddo

          ! upper-most model level:
          do i=0,ni+2
            dum1(i,j,nk+1) = cgt1*ua(i,j,nk)+cgt2*ua(i,j,nk-1)+cgt3*ua(i,j,nk-2)
            dum2(i,j,nk+1) = cgt1*va(i,j,nk)+cgt2*va(i,j,nk-1)+cgt3*va(i,j,nk-2)
          enddo

          ! interior:
          do k=2,nk
          r2 = (sigmaf(k)-sigma(k-1))*rds(k)
          r1 = 1.0-r2
          do i=0,ni+2
            dum1(i,j,k) = r1*ua(i,j,k-1)+r2*ua(i,j,k)
            dum2(i,j,k) = r1*va(i,j,k-1)+r2*va(i,j,k)
          enddo
          enddo
        enddo
      ENDIF

      do n=1,6
        vmax = 0.0
        if(n.eq.1)then
          k=1
          text='VORSFC'
        elseif(n.eq.2)then
          k=n1km
          text='VOR1KM'
        elseif(n.eq.3)then
          k=n2km
          text='VOR2KM'
        elseif(n.eq.4)then
          k=n3km
          text='VOR3KM'
        elseif(n.eq.5)then
          k=n4km
          text='VOR4KM'
        elseif(n.eq.6)then
          k=n5km
          text='VOR5KM'
        endif
    kcheck:  IF( k.le.nk )THEN
        vmax=-9999999.
    IF( axisymm.eq.0 )THEN
      IF(.not.terrain_flag)THEN
        ! Cartesian grid, without terrain:
        do j=1+ibs,nj+1-ibn
        do i=1+ibw,ni+1-ibe
          vort=(va(i,j,k)-va(i-1,j,k))*rdx*uf(i)   &
              -(ua(i,j,k)-ua(i,j-1,k))*rdy*vf(j)
          vmax=max(vmax,vort)
        enddo
        enddo
      ELSE
        ! Cartesian grid, with terrain:
        do j=1+ibs,nj+1-ibn
        do i=1+ibw,ni+1-ibe
          r1 = zt/(zt-0.25*((zs(i-1,j-1)+zs(i,j))+(zs(i-1,j)+zs(i,j-1))))
          vort=( r1*(va(i,j,k)*rgzv(i,j)-va(i-1,j,k)*rgzv(i-1,j))*rdx*uf(i)  &
                +0.5*( (zt-sigmaf(k+1))*(dum2(i-1,j,k+1)+dum2(i,j,k+1))      &
                      -(zt-sigmaf(k  ))*(dum2(i-1,j,k  )+dum2(i,j,k  ))      &
                     )*rdsf(k)*r1*(rgzv(i,j)-rgzv(i-1,j))*rdx*uf(i) )        &
              -( r1*(ua(i,j,k)*rgzu(i,j)-ua(i,j-1,k)*rgzu(i,j-1))*rdy*vf(j)  &
                +0.5*( (zt-sigmaf(k+1))*(dum1(i,j-1,k+1)+dum1(i,j,k+1))      &
                      -(zt-sigmaf(k  ))*(dum1(i,j-1,k  )+dum1(i,j,k  ))      &
                     )*rdsf(k)*r1*(rgzu(i,j)-rgzu(i,j-1))*rdy*vf(j) )
          vmax=max(vmax,vort)
        enddo
        enddo
      ENDIF
    ELSE
        ! axisymmetric grid
        do j=1,nj+1
        do i=2,ni+1
          vort=(xh(i)*va(i,j,k)-xh(i-1)*va(i-1,j,k))*rdx*uf(i)/xf(i)
          vmax=max(vmax,vort)
        enddo
        enddo
    ENDIF
    ENDIF  kcheck
#ifdef MPI
        call MPI_REDUCE(vmax,var,1,MPI_REAL,MPI_MAX,0,   &
                        MPI_COMM_WORLD,ierr)
        vmax=var
        if(myid.eq.0)then
#endif
        write(6,100) text,vmax
        nstat = nstat + 1
        rstat(nstat) = vmax
#ifdef MPI
        endif
#endif
      ENDDO

100   format(2x,a6,':',1x,e13.6)

      if(timestats.ge.1) time_stat=time_stat+mytime()
 
      end subroutine vertvort


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

 
      subroutine calccfl(nstat,rstat,dt,acfl,uh,vh,mh,ua,va,wa)

      use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,nx,ny,                 &
                        rdx,rdy,rdz,myi1,myj1,adapt_dt,                   &
                        timestats,mytime,time_stat,stat_out,axisymm,myid

      use misclibs, only : check_for_stop

#ifdef MPI
      use mpi
#endif
      implicit none

      integer nstat
      real, dimension(stat_out) :: rstat
      real :: dt
      double precision :: acfl
      real, intent(in), dimension(ib:ie) :: uh
      real, intent(in), dimension(jb:je) :: vh
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: mh
      real, dimension(ib:ie+1,jb:je,kb:ke) :: ua
      real, dimension(ib:ie,jb:je+1,kb:ke) :: va
      real, dimension(ib:ie,jb:je,kb:ke+1) :: wa
 
      integer :: i,j,k,ierr
      integer imax,jmax,kmax
      integer imaxt(nk),jmaxt(nk),kmaxt(nk)
      real dtdx,dtdy,dtdz,cfl(nk),fmax
      real :: wsp
      integer :: loc
      real, dimension(2) :: mmax,nmax

      dtdx=0.5*dt*rdx
      dtdy=0.5*dt*rdy
      dtdz=0.5*dt*rdz

      cfl = -1.0
      imaxt = 0
      jmaxt = 0
      kmaxt = 0

!$omp parallel do default(shared)  &
!$omp private(i,j,k,wsp)
      do k=1,nk
      if(nx.gt.1.and.ny.gt.1)then
        do j=1,nj
        do i=1,ni
          wsp = sqrt( ( ((ua(i,j,k)+ua(i+1,j,k))*dtdx*uh(i))**2     &
                       +((va(i,j,k)+va(i,j+1,k))*dtdy*vh(j))**2 )   &
                       +((wa(i,j,k)+wa(i,j,k+1))*dtdz*mh(i,j,k))**2 )
          if( wsp.gt.cfl(k) )then
            cfl(k) = wsp
            imaxt(k)=i
            jmaxt(k)=j
            kmaxt(k)=k
          endif
        enddo
        enddo
      elseif(nx.gt.1)then
        do j=1,nj
        do i=1,ni
          wsp = sqrt( ((ua(i,j,k)+ua(i+1,j,k))*dtdx*uh(i))**2     &
                     +((wa(i,j,k)+wa(i,j,k+1))*dtdz*mh(i,j,k))**2 )
          if( wsp.gt.cfl(k) )then
            cfl(k) = wsp
            imaxt(k)=i
            jmaxt(k)=j
            kmaxt(k)=k
          endif
        enddo
        enddo
      elseif(axisymm.eq.0.and.ny.gt.1)then
        do j=1,nj
        do i=1,ni
          wsp = sqrt( ((va(i,j,k)+va(i,j+1,k))*dtdy*vh(j))**2     &
                     +((wa(i,j,k)+wa(i,j,k+1))*dtdz*mh(i,j,k))**2 )
          if( wsp.gt.cfl(k) )then
            cfl(k) = wsp
            imaxt(k)=i
            jmaxt(k)=j
            kmaxt(k)=k
          endif
        enddo
        enddo
      endif
      enddo

      fmax=-99999999.
      imax=1
      jmax=1
      kmax=1
      do k=1,nk
        if(cfl(k).gt.fmax)then
          fmax=cfl(k)
          imax=imaxt(k)
          jmax=jmaxt(k)
          kmax=kmaxt(k)
        endif
      enddo

#ifdef MPI
      mmax(1)=fmax
      mmax(2)=myid
      call MPI_ALLREDUCE(mmax,nmax,1,MPI_2REAL,MPI_MAXLOC,   &
                         MPI_COMM_WORLD,ierr)
      loc=nint(nmax(2))
      imax=imax+(myi1-1)
      jmax=jmax+(myj1-1)
      call MPI_BCAST(imax,1,MPI_INTEGER,loc,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(jmax,1,MPI_INTEGER,loc,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(kmax,1,MPI_INTEGER,loc,MPI_COMM_WORLD,ierr)
      fmax=nmax(1)
#endif

      if(myid.eq.0)then

      nstat = nstat + 1
      IF( adapt_dt.eq.1 )THEN
        write(6,100) 'CFLMAX',sngl(acfl),imax,jmax,kmax
        rstat(nstat) = sngl(acfl)
      ELSE
        write(6,100) 'CFLMAX',fmax,imax,jmax,kmax
        rstat(nstat) = fmax
      ENDIF
100   format(2x,a6,':',1x,f13.6,i5,i5,i5)

      endif

!!!      cflmax = fmax

      call check_for_stop()
 
      if(timestats.ge.1) time_stat=time_stat+mytime()
 
      end subroutine calccfl


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


      subroutine calcksmax(nstat,rstat,dt,uh,vh,mf,kmh,kmv,khh,khv)

      use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,                &
                        ibc,iec,jbc,jec,kbc,kec,axisymm,cm1setup,  &
                        rdx,rdy,rdz,idopbl,myid,myi1,myj1,         &
                        ipbl,horizturb,                            &
                        timestats,mytime,time_stat,stat_out

#ifdef MPI
      use mpi
#endif

      implicit none

      integer nstat
      real, dimension(stat_out) :: rstat
      real :: dt
      real, dimension(ib:ie) :: uh
      real, dimension(jb:je) :: vh
      real, dimension(ib:ie,jb:je,kb:ke+1) :: mf
      real, dimension(ibc:iec,jbc:jec,kbc:kec) :: kmh,kmv,khh,khv

      integer :: i,j,k,ierr
      integer imaxh,jmaxh,kmaxh
      integer imaxv,jmaxv,kmaxv
      integer imaxth(nk),jmaxth(nk),kmaxth(nk)
      integer imaxtv(nk),jmaxtv(nk),kmaxtv(nk)
      real dtdx,dtdy,dtdz,tem,ksh(nk),ksv(nk),fhmax,fvmax
      integer :: loc
      real, dimension(2) :: mmax,nmax

      dtdx=dt*rdx*rdx
      dtdy=dt*rdy*rdy
      dtdz=dt*rdz*rdz

!$omp parallel do default(shared)  &
!$omp private(i,j,k,tem)
      do k=2,nk
        ksh(k)=-99999.0
        ksv(k)=-99999.0
        do j=1,nj
        do i=1,ni
!!!          tem = max( abs(kmh(i,j,k))*dtdx*uh(i)*uh(i) ,   &
!!!                     abs(khh(i,j,k))*dtdx*uh(i)*uh(i) )
          tem = khh(i,j,k)*dtdx*uh(i)*uh(i)
          if( tem.gt.ksh(k) )then
            ksh(k)=tem
            imaxth(k)=i
            jmaxth(k)=j
            kmaxth(k)=k
          endif
!!!          tem = max( abs(kmh(i,j,k))*dtdy*vh(j)*vh(j) ,   &
!!!                     abs(khh(i,j,k))*dtdy*vh(j)*vh(j) )
          tem = khh(i,j,k)*dtdy*vh(j)*vh(j)
          if( tem.gt.ksh(k) )then
            ksh(k)=tem
            imaxth(k)=i
            jmaxth(k)=j
            kmaxth(k)=k
          endif
!!!          tem = max( abs(kmv(i,j,k))*dtdz*mf(i,j,k)*mf(i,j,k) ,   &
!!!                     abs(khv(i,j,k))*dtdz*mf(i,j,k)*mf(i,j,k) )
          tem = khv(i,j,k)*dtdz*mf(i,j,k)*mf(i,j,k)
          if( tem.gt.ksv(k) )then
            ksv(k)=tem
            imaxtv(k)=i
            jmaxtv(k)=j
            kmaxtv(k)=k
          endif
        enddo
        enddo
      enddo

      fhmax=-99999999.
      fvmax=-99999999.
      imaxh=1
      jmaxh=1
      kmaxh=1
      imaxv=1
      jmaxv=1
      kmaxv=1
      do k=2,nk
        if(ksh(k).gt.fhmax)then
          fhmax=ksh(k)
          imaxh=imaxth(k)
          jmaxh=jmaxth(k)
          kmaxh=kmaxth(k)
        endif
        if(ksv(k).gt.fvmax)then
          fvmax=ksv(k)
          imaxv=imaxtv(k)
          jmaxv=jmaxtv(k)
          kmaxv=kmaxtv(k)
        endif
      enddo

      if( cm1setup.eq.2 .and. idopbl .and. horizturb.eq.0 )then
        fhmax=0.0
        imaxh=0
        jmaxh=0
        kmaxh=0
      endif
      if( cm1setup.eq.2 .and. idopbl .and. ipbl.ne.2 )then
        fvmax=0.0
        imaxv=0
        jmaxv=0
        kmaxv=0
      endif

#ifdef MPI
      mmax(1)=fhmax
      mmax(2)=myid
      call MPI_ALLREDUCE(mmax,nmax,1,MPI_2REAL,MPI_MAXLOC,   &
                         MPI_COMM_WORLD,ierr)
      loc=nint(nmax(2))
      imaxh=imaxh+(myi1-1)
      jmaxh=jmaxh+(myj1-1)
      call MPI_BCAST(imaxh,1,MPI_INTEGER,loc,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(jmaxh,1,MPI_INTEGER,loc,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(kmaxh,1,MPI_INTEGER,loc,MPI_COMM_WORLD,ierr)
      fhmax=nmax(1)

      mmax(1)=fvmax
      mmax(2)=myid
      call MPI_ALLREDUCE(mmax,nmax,1,MPI_2REAL,MPI_MAXLOC,   &
                         MPI_COMM_WORLD,ierr)
      loc=nint(nmax(2))
      imaxv=imaxv+(myi1-1)
      jmaxv=jmaxv+(myj1-1)
      call MPI_BCAST(imaxv,1,MPI_INTEGER,loc,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(jmaxv,1,MPI_INTEGER,loc,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(kmaxv,1,MPI_INTEGER,loc,MPI_COMM_WORLD,ierr)
      fvmax=nmax(1)

      if(myid.eq.0)then
#endif

      write(6,100) 'KSHMAX',fhmax,imaxh,jmaxh,kmaxh

      nstat = nstat + 1
      rstat(nstat) = fhmax

      write(6,100) 'KSVMAX',fvmax,imaxv,jmaxv,kmaxv

      nstat = nstat + 1
      rstat(nstat) = fvmax

100   format(2x,a6,':',1x,g13.6,i5,i5,i5)

#ifdef MPI
      endif
#endif

      if(timestats.ge.1) time_stat=time_stat+mytime()

      end subroutine calcksmax


!CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
!CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
!CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC


      subroutine getrmw(nstat,rstat,xh,zh,ua,va)

      use input, only : ib,ie,jb,je,kb,ke,ni,nk,  &
                        timestats,mytime,time_stat,stat_out

      implicit none

      integer, intent(inout) :: nstat
      real, intent(inout), dimension(stat_out) :: rstat
      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
      real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua
      real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va

      integer :: i,k,imax,jmax,kmax
      real :: wspd
      real :: rmax,zmax,vmax

      integer, dimension(nk) :: imaxt,kmaxt
      real, dimension(nk) :: rmaxt,zmaxt,vmaxt

      ! Note:  only called from axisymmetric simulation

!$omp parallel do default(shared)  &
!$omp private(i,k,wspd)
      do k=1,nk
        vmaxt(k) = 0.0
        do i=1,ni
          wspd = sqrt( (0.5*(ua(i,1,k)+ua(i+1,1,k)))**2 + va(i,1,k)**2 )
          IF( wspd.ge.vmaxt(k) )THEN
            vmaxt(k) = wspd
            rmaxt(k) = xh(i)
            zmaxt(k) = zh(i,1,k)
            imaxt(k) = i
            kmaxt(k) = k
          ENDIF
        enddo
      enddo

      vmax = 0.0
      do k=1,nk
        IF( vmaxt(k).ge.vmax )THEN
          vmax = vmaxt(k)
          rmax = rmaxt(k)
          zmax = zmaxt(k)
          imax = imaxt(k)
          kmax = kmaxt(k)
        ENDIF
      enddo

      jmax = 1

      write(6,131) 'RMW   ',rmax,imax,jmax,kmax
      write(6,131) 'ZMW   ',zmax,imax,jmax,kmax
131   format(2x,a6,':',1x,f13.6,i5,i5,i5)

      nstat = nstat + 1
      rstat(nstat) = rmax
      nstat = nstat + 1
      rstat(nstat) = zmax

      if(timestats.ge.1) time_stat=time_stat+mytime()

      end subroutine getrmw


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


      subroutine calcmass(nstat,rstat,ruh,rvh,rmh,rho)

      use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,  &
                        myid,dx,dy,dz,               &
                        timestats,mytime,time_stat,stat_out

#ifdef MPI
      use mpi
#endif

      implicit none

      integer nstat
      real, dimension(stat_out) :: rstat
      real, dimension(ib:ie) :: ruh
      real, dimension(jb:je) :: rvh
      real, dimension(ib:ie,jb:je,kb:ke) :: rmh
      real, dimension(ib:ie,jb:je,kb:ke) :: rho
 
      integer :: i,j,k,ierr
      double precision :: tmass,var
      double precision, dimension(nk) :: foo
 
!$omp parallel do default(shared)  &
!$omp private(i,j,k)
      do k=1,nk
        foo(k)=0.0d0
        do j=1,nj
        do i=1,ni
          foo(k)=foo(k)+rho(i,j,k)*ruh(i)*rvh(j)*rmh(i,j,k)
        enddo
        enddo
      enddo
 
      tmass=0.0d0
      do k=1,nk
        tmass=tmass+foo(k)
      enddo

#ifdef MPI
      var=0.0d0
      call MPI_REDUCE(tmass,var,1,MPI_DOUBLE_PRECISION,MPI_SUM,0,   &
                      MPI_COMM_WORLD,ierr)
      tmass=var
      if(myid.eq.0)then
#endif

      tmass=tmass*(dx*dy*dz)
 
      write(6,100) 'TMASS ',tmass
100   format(2x,a6,':',1x,e13.6)
 
      nstat = nstat + 1
      rstat(nstat) = tmass

#ifdef MPI
      endif
#endif
 
      if(timestats.ge.1) time_stat=time_stat+mytime()
 
      end subroutine calcmass


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
 
 
      subroutine totmois(nstat,rstat,train,ruh,rvh,rmh,qv,ql,qi,rho)

      use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,  &
                        myid,dx,dy,dz,               &
                        timestats,mytime,time_stat,stat_out
#ifdef MPI
      use mpi
#endif

      implicit none

      integer nstat
      real, dimension(stat_out) :: rstat
      double precision :: train
      real, dimension(ib:ie) :: ruh
      real, dimension(jb:je) :: rvh
      real, dimension(ib:ie,jb:je,kb:ke) :: rmh
      real, dimension(ib:ie,jb:je,kb:ke) :: qv,ql,qi,rho
 
      integer :: i,j,k,ierr
      double precision :: tmass,var
      double precision, dimension(nk) :: foo

!$omp parallel do default(shared)  &
!$omp private(k)
      do k=1,nk
        foo(k)=0.0d0
      enddo
 
!$omp parallel do default(shared)  &
!$omp private(i,j,k)
      do k=1,nk
        do j=1,nj
        do i=1,ni
          foo(k)=foo(k)+rho(i,j,k)*(qv(i,j,k)+ql(i,j,k)+qi(i,j,k))*ruh(i)*rvh(j)*rmh(i,j,k)
        enddo
        enddo
      enddo
 
      tmass=0.0d0
      do k=1,nk
        tmass=tmass+foo(k)
      enddo

#ifdef MPI
      var=0.0d0
      call MPI_REDUCE(tmass,var,1,MPI_DOUBLE_PRECISION,MPI_SUM,0,   &
                      MPI_COMM_WORLD,ierr)
      tmass=var
      if(myid.eq.0)then
#endif

!!!      tmass=tmass*(dx*dy*dz)+train
      ! cm1r18:  do not include rain:
      tmass=tmass*(dx*dy*dz)

      write(6,100) 'TMOIS ',tmass
100   format(2x,a6,':',1x,e13.6)
 
      nstat = nstat + 1
      rstat(nstat) = tmass

#ifdef MPI
      endif
#endif
 
      if(timestats.ge.1) time_stat=time_stat+mytime()
 
      end subroutine totmois


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


      subroutine totq(nstat,rstat,ruh,rvh,rmh,q,rho,aname)

      use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,  &
                        myid,dx,dy,dz,               &
                        timestats,mytime,time_stat,stat_out

#ifdef MPI
      use mpi
#endif

      implicit none

      integer nstat
      real, dimension(stat_out) :: rstat
      real, dimension(ib:ie) :: ruh
      real, dimension(jb:je) :: rvh
      real, dimension(ib:ie,jb:je,kb:ke) :: rmh
      real, dimension(ib:ie,jb:je,kb:ke) :: q,rho
      character(len=6) :: aname

      integer :: i,j,k,ierr
      double precision :: tmass,var
      double precision, dimension(nk) :: foo

!$omp parallel do default(shared)  &
!$omp private(k)
      do k=1,nk
        foo(k)=0.0d0
      enddo

!$omp parallel do default(shared)  &
!$omp private(i,j,k)
      do k=1,nk
      do j=1,nj
      do i=1,ni
        foo(k)=foo(k)+rho(i,j,k)*q(i,j,k)*ruh(i)*rvh(j)*rmh(i,j,k)
      enddo
      enddo
      enddo

      tmass=0.0d0
      do k=1,nk
        tmass=tmass+foo(k)
      enddo

#ifdef MPI
      var=0.0d0
      call MPI_REDUCE(tmass,var,1,MPI_DOUBLE_PRECISION,MPI_SUM,0,   &
                      MPI_COMM_WORLD,ierr)
      tmass=var
      if(myid.eq.0)then
#endif

      tmass=tmass*(dx*dy*dz)

      write(6,100) aname,tmass
100   format(2x,a6,':',1x,e13.6)

      nstat = nstat + 1
      rstat(nstat) = tmass

#ifdef MPI
      endif
#endif

      if(timestats.ge.1) time_stat=time_stat+mytime()

      end subroutine totq


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
 
 
      subroutine calcener(nstat,rstat,ruh,rvh,zh,rmh,pi0,th0,rho,ua,va,wa,ppi,tha,   &
                          qv,ql,qi,vr)

      use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,    &
                        myid,dx,dy,dz,umove,vmove,     &
                        timestats,mytime,time_stat,stat_out
      use constants, only : cv,cvv,cpl,cpi,g,lv1,ls1

#ifdef MPI
      use mpi
#endif
      implicit none

      integer nstat
      real, dimension(stat_out) :: rstat
      real, dimension(ib:ie) :: ruh
      real, dimension(jb:je) :: rvh
      real, dimension(ib:ie,jb:je,kb:ke) :: zh,rmh,pi0,th0
      real, dimension(ib:ie,jb:je,kb:ke) :: rho
      real, dimension(ib:ie+1,jb:je,kb:ke) :: ua
      real, dimension(ib:ie,jb:je+1,kb:ke) :: va
      real, dimension(ib:ie,jb:je,kb:ke+1) :: wa
      real, dimension(ib:ie,jb:je,kb:ke) :: ppi,tha,qv,ql,qi,vr
 
      integer :: i,j,k,ierr
      double precision :: u,v,w,tmp,qtot,ek,ei,ep,et,le,var,tem
      double precision, dimension(nk) :: foo1,foo2,foo3,foo4

!$omp parallel do default(shared)  &
!$omp private(i,j,k,u,v,w,tmp,qtot,tem)
      do k=1,nk
        foo1(k)=0.0d0      ! = ek
        foo2(k)=0.0d0      ! = ei
        foo3(k)=0.0d0      ! = ep
        foo4(k)=0.0d0      ! = le
        do j=1,nj
        do i=1,ni
          tem=ruh(i)*rvh(j)*rmh(i,j,k)
          u=umove+0.5*(ua(i,j,k)+ua(i+1,j,k))
          v=vmove+0.5*(va(i,j,k)+va(i,j+1,k))
          w=0.5*(wa(i,j,k)+wa(i,j,k+1))
          qtot=qv(i,j,k)+ql(i,j,k)+qi(i,j,k)
          foo1(k)=foo1(k)+rho(i,j,k)*tem*(1.0+qtot)*0.5*(        &
                         0.5*( ua(i,j,k)**2 + ua(i+1,j,k)**2 )   &
                        +0.5*( va(i,j,k)**2 + va(i,j+1,k)**2 )   &
                        +0.5*( wa(i,j,k)**2 + wa(i,j,k+1)**2 ) ) &
               +ql(i,j,k)*rho(i,j,k)*tem*0.5*(vr(i,j,k)**2-2.0*w*vr(i,j,k))
          tmp=(th0(i,j,k)+tha(i,j,k))*(pi0(i,j,k)+ppi(i,j,k))
          foo2(k)=foo2(k)+rho(i,j,k)*tem*(cv+cvv*qv(i,j,k))*tmp
          foo3(k)=foo3(k)+rho(i,j,k)*tem*(1.0+qtot)*g*zh(i,j,k)
          foo4(k)=foo4(k)+rho(i,j,k)*tem*ql(i,j,k)*(cpl*tmp-lv1)   &
                         +rho(i,j,k)*tem*qi(i,j,k)*(cpi*tmp-ls1)
        enddo
        enddo
      enddo

      ek=0.0d0
      ei=0.0d0
      ep=0.0d0
      le=0.0d0
 
      do k=1,nk
        ek=ek+foo1(k)
        ei=ei+foo2(k)
        ep=ep+foo3(k)
        le=le+foo4(k)
      enddo

      ek=ek*(dx*dy*dz)
      ei=ei*(dx*dy*dz)
      ep=ep*(dx*dy*dz)
      le=le*(dx*dy*dz)

#ifdef MPI
      var=0.0d0
      call MPI_REDUCE(ek,var,1,MPI_DOUBLE_PRECISION,MPI_SUM,0,   &
                      MPI_COMM_WORLD,ierr)
      ek=var
      var=0.0d0
      call MPI_REDUCE(ei,var,1,MPI_DOUBLE_PRECISION,MPI_SUM,0,   &
                      MPI_COMM_WORLD,ierr)
      ei=var
      var=0.0d0
      call MPI_REDUCE(ep,var,1,MPI_DOUBLE_PRECISION,MPI_SUM,0,   &
                      MPI_COMM_WORLD,ierr)
      ep=var
      var=0.0d0
      call MPI_REDUCE(le,var,1,MPI_DOUBLE_PRECISION,MPI_SUM,0,   &
                      MPI_COMM_WORLD,ierr)
      le=var
      if(myid.eq.0)then
#endif

      et=ek+ei+ep+le
 
      write(6,100) 'TENERG',et
100   format(2x,a6,':',1x,e13.6)

      nstat = nstat + 1
      rstat(nstat) = ek
      nstat = nstat + 1
      rstat(nstat) = ei
      nstat = nstat + 1
      rstat(nstat) = ep
      nstat = nstat + 1
      rstat(nstat) = le
      nstat = nstat + 1
      rstat(nstat) = et

#ifdef MPI
      endif
#endif
 
      if(timestats.ge.1) time_stat=time_stat+mytime()
 
      end subroutine calcener


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
 
 
      subroutine calcmoe(nstat,rstat,ruh,rvh,rmh,rho,ua,va,wa,qv,ql,qi,vr)

      use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,    &
                        umove,vmove,dx,dy,dz,myid,     &
                        timestats,mytime,time_stat,stat_out
#ifdef MPI
      use mpi
#endif

      implicit none
 
      integer nstat
      real, dimension(stat_out) :: rstat
      real, dimension(ib:ie) :: ruh
      real, dimension(jb:je) :: rvh
      real, dimension(ib:ie,jb:je,kb:ke) :: rmh
      real, dimension(ib:ie,jb:je,kb:ke) :: rho
      real, dimension(ib:ie+1,jb:je,kb:ke) :: ua
      real, dimension(ib:ie,jb:je+1,kb:ke) :: va
      real, dimension(ib:ie,jb:je,kb:ke+1) :: wa
      real, dimension(ib:ie,jb:je,kb:ke) :: qv,ql,qi,vr
 
      integer :: i,j,k,ierr
      double precision :: tmu,tmv,tmw,qtot,var,tem
      double precision, dimension(nk) :: foo1,foo2,foo3

!$omp parallel do default(shared)  &
!$omp private(k)
      do k=1,nk
        foo1(k)=0.0d0
        foo2(k)=0.0d0
        foo3(k)=0.0d0
      enddo
 
!$omp parallel do default(shared)  &
!$omp private(i,j,k,qtot,tem)
      do k=1,nk
        do j=1,nj
        do i=1,ni
          qtot=qv(i,j,k)+ql(i,j,k)+qi(i,j,k)
          tem=ruh(i)*rvh(j)*rmh(i,j,k)
          foo1(k)=foo1(k)   &
                +rho(i,j,k)*tem*(1.0+qtot)*( umove+0.5*(ua(i,j,k)+ua(i+1,j,k)) )
          foo2(k)=foo2(k)   &
                +rho(i,j,k)*tem*(1.0+qtot)*( vmove+0.5*(va(i,j,k)+va(i,j+1,k)) )
          foo3(k)=foo3(k)                                                &
                +rho(i,j,k)*tem*(1.0+qtot)*( 0.5*(wa(i,j,k)+wa(i,j,k+1)) )   &
                -rho(i,j,k)*tem*ql(i,j,k)*vr(i,j,k)
        enddo
        enddo
      enddo

      tmu=0.0d0
      tmv=0.0d0
      tmw=0.0d0
      do k=1,nk
        tmu=tmu+foo1(k)
        tmv=tmv+foo2(k)
        tmw=tmw+foo3(k)
      enddo

      tmu=tmu*(dx*dy*dz)
      tmv=tmv*(dx*dy*dz)
      tmw=tmw*(dx*dy*dz)

#ifdef MPI
      var=0.0d0
      call MPI_REDUCE(tmu,var,1,MPI_DOUBLE_PRECISION,MPI_SUM,0,  &
                      MPI_COMM_WORLD,ierr)
      tmu=var
      var=0.0d0
      call MPI_REDUCE(tmv,var,1,MPI_DOUBLE_PRECISION,MPI_SUM,0,  &
                      MPI_COMM_WORLD,ierr)
      tmv=var
      var=0.0d0
      call MPI_REDUCE(tmw,var,1,MPI_DOUBLE_PRECISION,MPI_SUM,0,  &
                      MPI_COMM_WORLD,ierr)
      tmw=var
      if(myid.eq.0)then
#endif
 
      write(6,100) 'TMU   ',tmu
      write(6,100) 'TMV   ',tmv
      write(6,100) 'TMW   ',tmw
100   format(2x,a6,':',1x,e13.6)
 
      nstat = nstat + 1
      rstat(nstat) = tmu
      nstat = nstat + 1
      rstat(nstat) = tmv
      nstat = nstat + 1
      rstat(nstat) = tmw

#ifdef MPI
      endif
#endif
 
      if(timestats.ge.1) time_stat=time_stat+mytime()
 
      end subroutine calcmoe


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


      subroutine tmf(nstat,rstat,ruh,rvh,rho,wa)

      use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,    &
                        dx,dy,myid,                    &
                        timestats,mytime,time_stat,stat_out

#ifdef MPI
      use mpi
#endif

      implicit none

      integer nstat
      real, dimension(stat_out) :: rstat
      real, dimension(ib:ie) :: ruh
      real, dimension(jb:je) :: rvh
      real, dimension(ib:ie,jb:je,kb:ke) :: rho
      real, dimension(ib:ie,jb:je,kb:ke+1) :: wa

      integer :: i,j,k,ierr
      double precision :: tmfu,tmfd,mf,var
      double precision, dimension(nk) :: foo1,foo2

!$omp parallel do default(shared)  &
!$omp private(i,j,k,mf)
      do k=1,nk
        foo1(k)=0.0d0
        foo2(k)=0.0d0
        do j=1,nj
        do i=1,ni
          mf=rho(i,j,k)*0.5*(wa(i,j,k)+wa(i,j,k+1))*ruh(i)*rvh(j)
          foo1(k)=foo1(k)+max(mf,0.0d0)
          foo2(k)=foo2(k)+min(mf,0.0d0)
        enddo
        enddo
      enddo

      tmfu=0.0d0
      tmfd=0.0d0
      do k=1,nk
        tmfu=tmfu+foo1(k)
        tmfd=tmfd+foo2(k)
      enddo

#ifdef MPI
      var=0.0d0
      call MPI_REDUCE(tmfu,var,1,MPI_DOUBLE_PRECISION,MPI_SUM,0,  &
                      MPI_COMM_WORLD,ierr)
      tmfu=var
      var=0.0d0
      call MPI_REDUCE(tmfd,var,1,MPI_DOUBLE_PRECISION,MPI_SUM,0,  &
                      MPI_COMM_WORLD,ierr)
      tmfd=var
      if(myid.eq.0)then
#endif

      tmfu=tmfu*dx*dy
      tmfd=tmfd*dx*dy

      write(6,100) 'TMFU  ',tmfu
      write(6,100) 'TMFD  ',tmfd
100   format(2x,a6,':',1x,e13.6)

      nstat = nstat + 1
      rstat(nstat) = tmfu
      nstat = nstat + 1
      rstat(nstat) = tmfd

#ifdef MPI
      endif
#endif

      if(timestats.ge.1) time_stat=time_stat+mytime()

      end subroutine tmf


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  END MODULE statpack_module

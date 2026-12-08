!-----------------------------------------------------------------------
!
!  WRF framework modules used (but not needed) by the fast spectral bin
!  microphysics (module_mp_fast_sbm.F).  The WRF routines it calls
!  (wrf_message, wrf_debug, wrf_error_fatal, wrf_dm_on_monitor,
!  wrf_dm_bcast_bytes, ...) are CM1's versions in module_ra_etc.F:
!  every processor reads the lookup tables itself (wrf_dm_on_monitor is
!  true everywhere, the broadcasts do nothing).
!
!-----------------------------------------------------------------------

      module module_domain
      end module module_domain

      module module_dm
      end module module_dm

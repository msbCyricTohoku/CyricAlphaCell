! ==============================================================================
! CyricAlphaCell: Cellular Alpha Microdosimetry Monte Carlo (optimized)
! Version 1.0.1
! ==============================================================================
! Description: A high-performance, OpenMP-accelerated track-structure 
!              Monte Carlo framework for precision internal alpha dosimetry 
!              in cell colonies.
!
! Authors:     Mehrdad S. Beni and Hiroshi Watabe
! Institution: RARiS (formerly CYRIC) Nuclear Lab
!              Tohoku University, Sendai, Japan
!
! License:     Distributed under the GNU General Public License (GPL)
! ==============================================================================
module tally_mod
  use types_mod
  implicit none

  real(8) :: dE_bin
  real(8) :: dLET_bin
  real(8), allocatable :: dose_nuc(:)
  real(8), allocatable :: dose_cyto(:)
  real(8), allocatable :: dose_nuc_sq(:)
  real(8), allocatable :: dose_cyto_sq(:)
  integer, allocatable :: hits_nuc(:)
  integer, allocatable :: hits_cyto(:)
  real(8), allocatable :: spec_nuc(:,:)
  real(8), allocatable :: spec_cyto(:,:)

  !nuclear microdosimetry tallies
  real(8), allocatable :: let_hist_nuc(:,:)
  real(8), allocatable :: sum_z_nuc(:)
  real(8), allocatable :: sum_z2_nuc(:)
  integer, allocatable :: hit_events_nuc(:)

  !cac sed water energy weight tallu
  real(8), allocatable :: sed_wgt(:,:)
  real(8), allocatable :: t_sed_wgt(:,:,:)

  integer :: max_threads
  real(8), allocatable :: t_spec_nuc(:,:,:)
  real(8), allocatable :: t_spec_cyto(:,:,:)
  real(8), allocatable :: t_let_hist_nuc(:,:,:)

contains

  subroutine init_tallies()
    allocate(dose_nuc(num_cells))
    dose_nuc = 0.0d0
    allocate(dose_cyto(num_cells))
    dose_cyto = 0.0d0
    allocate(dose_nuc_sq(num_cells))
    dose_nuc_sq = 0.0d0
    allocate(dose_cyto_sq(num_cells))
    dose_cyto_sq = 0.0d0
    allocate(hits_nuc(num_cells))
    hits_nuc = 0
    allocate(hits_cyto(num_cells))
    hits_cyto = 0
    allocate(spec_nuc(NUM_EBINS, num_cells))
    spec_nuc = 0.0d0
    allocate(spec_cyto(NUM_EBINS, num_cells))
    spec_cyto = 0.0d0
    allocate(let_hist_nuc(LET_BINS, num_cells))
    let_hist_nuc = 0.0d0
    allocate(sum_z_nuc(num_cells))
    sum_z_nuc = 0.0d0
    allocate(sum_z2_nuc(num_cells))
    sum_z2_nuc = 0.0d0
    allocate(hit_events_nuc(num_cells))
    hit_events_nuc = 0

    allocate(sed_wgt(sed_nE, num_cells))
    sed_wgt = 0.0d0

    dE_bin = (src_E0 * 1.1d0) / real(NUM_EBINS, 8)
    dLET_bin = LET_MAX_KEV / real(LET_BINS, 8)

    max_threads = omp_get_max_threads()
    allocate(t_spec_nuc(NUM_EBINS, num_cells, 0:max_threads-1))
    t_spec_nuc = 0.0d0
    allocate(t_spec_cyto(NUM_EBINS, num_cells, 0:max_threads-1))
    t_spec_cyto = 0.0d0
    allocate(t_let_hist_nuc(LET_BINS, num_cells, 0:max_threads-1))
    t_let_hist_nuc = 0.0d0
    allocate(t_sed_wgt(sed_nE, num_cells, 0:max_threads-1))
    t_sed_wgt = 0.0d0
  end subroutine init_tallies
  !********************************************************

  subroutine gather_thread_tallies()
    integer :: t
    do t = 0, max_threads - 1
       spec_nuc     = spec_nuc     + t_spec_nuc(:,:,t)
       spec_cyto    = spec_cyto    + t_spec_cyto(:,:,t)
       let_hist_nuc = let_hist_nuc + t_let_hist_nuc(:,:,t)
       sed_wgt      = sed_wgt      + t_sed_wgt(:,:,t)
    end do
  end subroutine gather_thread_tallies
  !****************************************************

  real(8) function calc_rel_error(s1, s2, n)
    real(8), intent(in) :: s1
    real(8), intent(in) :: s2
    integer, intent(in) :: n
    real(8) :: var
    if (n <= 1 .or. s1 <= 0.0d0) then
       calc_rel_error = 0.0d0
       return
    end if
    var = (s2 - (s1**2)/real(n, 8)) / real(n-1, 8)
    if (var < 0.0d0) var = 0.0d0
    calc_rel_error = sqrt(var / real(n, 8)) / (s1 / real(n, 8))
  end function calc_rel_error
  !************************************************

  subroutine score_tally(c_id, region, dE, ds, E_kin, let_val, t_id)
    integer, intent(in) :: c_id
    integer, intent(in) :: region
    real(8), intent(in) :: dE
    real(8), intent(in) :: ds
    real(8), intent(in) :: E_kin
    real(8), intent(in) :: let_val
    integer, intent(in) :: t_id
    integer :: ie
    integer :: ie_let
    real(8) :: let_kev_um

    if (c_id < 1 .or. c_id > num_cells) return

    if (region == 1 .and. dE > 0.0d0 .and. let_val > 0.0d0) then
        let_kev_um = let_val * 0.1d0
        ie_let = int(let_kev_um / dLET_bin) + 1
        if (ie_let >= 1 .and. ie_let <= LET_BINS) then
            t_let_hist_nuc(ie_let, c_id, t_id) = t_let_hist_nuc(ie_let, c_id, t_id) + dE
        end if
    end if

    ie = int(E_kin / dE_bin) + 1
    if (ds > 0.0d0 .and. ie >= 1 .and. ie <= NUM_EBINS) then
        if (region == 1) t_spec_nuc(ie, c_id, t_id) = t_spec_nuc(ie, c_id, t_id) + ds
        if (region == 2) t_spec_cyto(ie, c_id, t_id) = t_spec_cyto(ie, c_id, t_id) + ds
    end if
  end subroutine score_tally
  !*******************************************************

  subroutine score_sed_weight(c_id, E_MeV, w_water, t_id)
    integer, intent(in) :: c_id
    real(8), intent(in) :: E_MeV
    real(8), intent(in) :: w_water
    integer, intent(in) :: t_id
    integer :: lo
    integer :: hi
    integer :: mid
    real(8) :: f

    if (c_id < 1 .or. c_id > num_cells .or. w_water <= 0.0d0) return

    if (E_MeV <= sed_E(1)) then
       t_sed_wgt(1, c_id, t_id) = t_sed_wgt(1, c_id, t_id) + w_water
       return
    else if (E_MeV >= sed_E(sed_nE)) then
       t_sed_wgt(sed_nE, c_id, t_id) = t_sed_wgt(sed_nE, c_id, t_id) + w_water
       return
    end if

    lo = 1
    hi = sed_nE
    do while (hi - lo > 1)
       mid = (lo + hi) / 2
       if (sed_E(mid) <= E_MeV) then
          lo = mid
       else
          hi = mid
       end if
    end do

    f = log(E_MeV / sed_E(lo)) / log(sed_E(hi) / sed_E(lo))
    t_sed_wgt(lo, c_id, t_id) = t_sed_wgt(lo, c_id, t_id) + (1.0d0 - f) * w_water
    t_sed_wgt(hi, c_id, t_id) = t_sed_wgt(hi, c_id, t_id) + f * w_water
  end subroutine score_sed_weight
  !*******************************************************

  subroutine write_tallies(nps)
    integer, intent(in) :: nps
    integer :: i
    integer :: j
    real(8) :: vol_nuc
    real(8) :: vol_cyto
    real(8) :: mass_nuc
    real(8) :: mass_cyto
    real(8) :: zF
    real(8) :: zD
    real(8) :: zD_star
    real(8) :: let_D
    real(8) :: sum_let_dose
    real(8) :: lambda
    real(8) :: p0
    real(8) :: surv
    real(8) :: rbe
    real(8) :: D_target
    real(8) :: D_xray
    real(8) :: det
    real(8) :: alpha_x
    real(8) :: beta_x
    real(8) :: alpha_alpha
    real(8) :: tot_w
    real(8) :: norm_y
    real(8) :: yD
    real(8) :: y_star
    real(8) :: y_m
    real(8) :: w_m
    real(8), allocatable :: cell_ydy(:,:)
    real(8) :: ln_s

    alpha_x  = bio_alpha_x
    beta_x   = bio_beta_x
    D_target = bio_target_dose

    !cellular macroscopic dosimetry (for mat dens. mat_rho)
    open(90, file=trim(out_dir)//'/cellular_dosimetry.dat', status='replace')
    write(90, '(A)') "# Cell_ID  Nuc_Dose(Gy)  Nuc_Err(Frac) Cyto_Dose(Gy) Cyto_Err(Frac) Nuc_Trks Cyto_Trks"
    
    do i = 1, num_cells
        vol_nuc  = 4.1887902d0 * (cells_r_nuc(i)**3)
        vol_cyto = 4.1887902d0 * (cells_r_cyto(i)**3) - vol_nuc

        mass_nuc  = vol_nuc * mat_rho / 1000.0d0
        mass_cyto = vol_cyto * mat_rho / 1000.0d0

        write(90, '(I8, 4ES14.5, 2I10)') i, &
            (dose_nuc(i) * 1.602d-13) / mass_nuc / real(nps, 8), &
            calc_rel_error(dose_nuc(i), dose_nuc_sq(i), nps), &
            (dose_cyto(i) * 1.602d-13) / mass_cyto / real(nps, 8), &
            calc_rel_error(dose_cyto(i), dose_cyto_sq(i), nps), &
            hits_nuc(i), hits_cyto(i)
    end do
    close(90)

    !radiobio and true y-based MKM in water
    allocate(cell_ydy(sed_nY, num_cells))
    cell_ydy = 0.0d0

    open(91, file=trim(out_dir)//'/radiobiology_rbe.dat', status='replace')
    write(91, '("# Target Dose = ", F5.2, " Gy | Baseline X-ray: a=", F6.3, ", b=", F6.3, " | MKM in Liquid Water (y0=", F5.1, " keV/um)")') &
        bio_target_dose, bio_alpha_x, bio_beta_x, MKM_Y0
    write(91, '(A)') "# Cell_ID  z_F(Gy)      z_1D(Gy)     LET_D_w(keV/um) Mean_Hits    Prob_0_Hits  Surv_Frac    RBE          y_D(keV/um)  y_star(keV/um)"
    do i = 1, num_cells
        if (hit_events_nuc(i) > 0) then
            zF = sum_z_nuc(i) / real(hit_events_nuc(i), 8)

            let_D = 0.0d0
            sum_let_dose = 0.0d0
            
            do j = 1, LET_BINS
                if (let_hist_nuc(j, i) > 0.0d0) then
                    let_D = let_D + ((real(j,8)-0.5d0)*dLET_bin) * let_hist_nuc(j, i)
                    sum_let_dose = sum_let_dose + let_hist_nuc(j, i)
                end if
             end do
             
            if (sum_let_dose > 0.0d0) then
               let_D = let_D / sum_let_dose
            else
               let_D = 0.0d0
            end if

            if (zF > 0.0d0) then
                lambda = D_target / zF
                p0 = exp(-lambda)
            else
                lambda = 0.0d0
                p0 = 1.0d0
            end if

            !water y*d(y)
            tot_w   = sum(sed_wgt(:, i))
            yD      = 0.0d0
            y_star  = 0.0d0
            zD      = 0.0d0
            zD_star = 0.0d0

            if (tot_w > 0.0d0) then
               cell_ydy(:, i) = matmul(sed_ydy, sed_wgt(:, i)) / tot_w

               norm_y = 0.0d0
               do j = 1, sed_nY
                  y_m = sed_y_mid(j)
                  w_m = cell_ydy(j, i) * sed_dln_y(j)   ! = d(y)*dy

                  !print*, sed_dln_y(j)
                  
                  norm_y = norm_y + w_m
                  yD     = yD + y_m * w_m
                  !print*, yD
                  !pause
                  y_star = y_star + ((MKM_Y0**2) / y_m) * &
                           (1.0d0 - exp(-(y_m / MKM_Y0)**2)) * w_m
               end do

               if (norm_y > 0.0d0) then
                  yD     = yD / norm_y
                  y_star = y_star / norm_y
               end if

               zD      = (0.204d0 * yD)     / (WATER_RHO * (bio_domain_d**2))
               zD_star = (0.204d0 * y_star) / (WATER_RHO * (bio_domain_d**2))
            end if

            alpha_alpha = alpha_x + beta_x * zD_star

            ln_s = alpha_alpha * D_target + beta_x * D_target**2

            !surv = exp(-alpha_alpha * D_target - beta_x * D_target**2)
            surv = exp(-ln_s)

            !det = alpha_x**2 - 4.0d0 * beta_x * log(max(surv, 1.0d-30))

            det  = alpha_x**2 + 4.0d0 * beta_x * ln_s

            if (det >= 0.0d0) then
                D_xray = (-alpha_x + sqrt(det)) / (2.0d0 * beta_x)
                rbe = D_xray / D_target
            else
                rbe = 1.0d0
            end if

            write(91, '(I8, 9ES13.4)') i, zF, zD, let_D, lambda, p0, surv, rbe, yD, y_star
        end if
    end do
    close(91)

    !aqua lineal energy spectra y*d(y)
    open(92, file=trim(out_dir)//'/microdosimetry_ydy_spectra.dat', status='replace')
    
    write(92, '(A)') "# Lineal Energy Distribution y*d(y) in Water (CAC Microdosimetry DB)"
    write(92, '(A, F6.3, A)') "# Dynamic Target Diameter: ", bio_domain_d, " um"
    write(92, '(A)') "# y(keV/um)  Cell_1_yd(y)  Cell_2_yd(y)  Cell_3_yd(y) ..."
    
    do j = 1, sed_nY
        write(92, '(ES12.4)', advance='no') sed_y_mid(j)
        do i = 1, num_cells
            write(92, '(ES14.5)', advance='no') cell_ydy(j, i)
        end do
        write(92, *) ""
     end do
     
    close(92)

    deallocate(cell_ydy)

    !dose-averaged LET spectrum in aqua!
    open(93, file=trim(out_dir)//'/let_spectra.dat', status='replace')
    write(93, '(A)') "# Dose-Averaged LET Spectrum in Water (L_D,water)"
    write(93, '(A)') "# LET_water(keV/um)  Cell_1_Dose  Cell_2_Dose  Cell_3_Dose ..."
    do j = 1, LET_BINS
        write(93, '(ES12.4)', advance='no') (real(j,8)-0.5d0)*dLET_bin
        do i = 1, num_cells
            write(93, '(ES14.5)', advance='no') let_hist_nuc(j, i) / (dLET_bin * real(nps, 8))
        end do
        write(93, *) ""
    end do
    close(93)

    print*, ">> microdosimetry results generated in: ", trim(out_dir)
  end subroutine write_tallies

end module tally_mod

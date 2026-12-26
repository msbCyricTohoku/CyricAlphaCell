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
    real(8) :: zD_nuc
    real(8) :: zD_x
    real(8) :: let_D
    real(8) :: sum_let_dose
    real(8) :: lambda
    real(8) :: p0
    real(8) :: p1
    real(8) :: hit_frac
    real(8) :: hits_per_gy
    real(8) :: surv
    real(8) :: rbe
    real(8) :: D_target
    real(8) :: D_xray
    real(8) :: det
    real(8) :: alpha_x
    real(8) :: beta_x
    real(8) :: alpha_0
    real(8) :: alpha_alpha
    real(8) :: tot_w
    real(8) :: norm_y
    real(8) :: yD
    real(8) :: y_star
    real(8) :: y_m
    real(8) :: w_m
    real(8) :: ln_s
    real(8) :: D_mean_nuc
    real(8) :: D_scaled
    real(8) :: ln_s_cell
    real(8) :: surv_cell
    real(8) :: s_pop
    real(8), allocatable :: cell_ydy(:,:)
    real(8), allocatable :: d_nuc_cell(:)
    real(8), allocatable :: arr_zF(:)
    real(8), allocatable :: arr_zD(:)
    real(8), allocatable :: arr_let_D(:)
    real(8), allocatable :: arr_lambda(:)
    real(8), allocatable :: arr_p0(:)
    real(8), allocatable :: arr_surv_iso(:)
    real(8), allocatable :: arr_rbe(:)
    real(8), allocatable :: arr_yD(:)
    real(8), allocatable :: arr_y_star(:)
    real(8), allocatable :: arr_zD_nuc(:)
    real(8), allocatable :: arr_p1(:)
    real(8), allocatable :: arr_hit_frac(:)
    real(8), allocatable :: arr_hits_per_gy(:)
    real(8), allocatable :: arr_alpha_mkm(:)
    real(8), allocatable :: arr_d_scaled(:)
    real(8), allocatable :: arr_surv_cell(:)

    alpha_x  = bio_alpha_x
    beta_x   = bio_beta_x
    D_target = bio_target_dose

    !derive zero-LET intercept alpha_0 from reference photon y_D,X
    zD_x    = (0.204d0 * bio_yd_x) / (WATER_RHO * (bio_domain_d**2))
    alpha_0 = alpha_x - beta_x * zD_x
    if (alpha_0 < 0.0d0) then
       print *, ">> WARNING: derived alpha_0 < 0 (", alpha_0, "); check bio_alpha_x, bio_beta_x, bio_yd_x, bio_domain_d"
    end if

    allocate(d_nuc_cell(num_cells))
    d_nuc_cell = 0.0d0

    !cellular macroscopic dosimetry (for mat dens. mat_rho)
    open(90, file=trim(out_dir)//'/cellular_dosimetry.dat', status='replace')
    write(90, '(A)') "# Cell_ID  Nuc_Dose(Gy)  Nuc_Err(Frac) Cyto_Dose(Gy) Cyto_Err(Frac) Nuc_Trks Cyto_Trks"
    
    do i = 1, num_cells
        vol_nuc  = 4.1887902d0 * (cells_r_nuc(i)**3)
        vol_cyto = 4.1887902d0 * (cells_r_cyto(i)**3) - vol_nuc

        mass_nuc  = vol_nuc * mat_rho / 1000.0d0
        mass_cyto = vol_cyto * mat_rho / 1000.0d0

        d_nuc_cell(i) = (dose_nuc(i) * 1.602d-13) / mass_nuc / real(nps, 8)

        write(90, '(I8, 4ES14.5, 2I10)') i, &
            d_nuc_cell(i), &
            calc_rel_error(dose_nuc(i), dose_nuc_sq(i), nps), &
            (dose_cyto(i) * 1.602d-13) / mass_cyto / real(nps, 8), &
            calc_rel_error(dose_cyto(i), dose_cyto_sq(i), nps), &
            hits_nuc(i), hits_cyto(i)
    end do
    close(90)

    !arithmetic mean nuclear dose per source particle across all modeled cells
    D_mean_nuc = sum(d_nuc_cell) / real(num_cells, 8)

    !radiobio and true y-based MKM in water
    allocate(cell_ydy(sed_nY, num_cells))
    allocate(arr_zF(num_cells), arr_zD(num_cells), arr_let_D(num_cells))
    allocate(arr_lambda(num_cells), arr_p0(num_cells), arr_surv_iso(num_cells))
    allocate(arr_rbe(num_cells), arr_yD(num_cells), arr_y_star(num_cells))
    allocate(arr_zD_nuc(num_cells), arr_p1(num_cells), arr_hit_frac(num_cells))
    allocate(arr_hits_per_gy(num_cells), arr_alpha_mkm(num_cells))
    allocate(arr_d_scaled(num_cells), arr_surv_cell(num_cells))

    cell_ydy        = 0.0d0
    arr_zF          = 0.0d0
    arr_zD          = 0.0d0
    arr_let_D       = 0.0d0
    arr_lambda      = 0.0d0
    arr_p0          = 1.0d0
    arr_surv_iso    = 1.0d0
    arr_rbe         = 0.0d0
    arr_yD          = 0.0d0
    arr_y_star      = 0.0d0
    arr_zD_nuc      = 0.0d0
    arr_p1          = 0.0d0
    arr_hit_frac    = 0.0d0
    arr_hits_per_gy = 0.0d0
    arr_alpha_mkm   = alpha_0
    arr_d_scaled    = 0.0d0
    arr_surv_cell   = 1.0d0

    do i = 1, num_cells
        if (D_mean_nuc > 0.0d0) then
            D_scaled = d_nuc_cell(i) * (D_target / D_mean_nuc)
        else
            D_scaled = 0.0d0
        end if
        arr_d_scaled(i) = D_scaled

        if (hit_events_nuc(i) > 0) then
            zF = sum_z_nuc(i) / real(hit_events_nuc(i), 8)
            if (sum_z_nuc(i) > 0.0d0) then
                zD_nuc = sum_z2_nuc(i) / sum_z_nuc(i)
            else
                zD_nuc = 0.0d0
            end if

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
                lambda      = D_target / zF
                p0          = exp(-lambda)
                p1          = lambda * p0
                hit_frac    = 1.0d0 - p0
                hits_per_gy = 1.0d0 / zF
            else
                lambda      = 0.0d0
                p0          = 1.0d0
                p1          = 0.0d0
                hit_frac    = 0.0d0
                hits_per_gy = 0.0d0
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

                  norm_y = norm_y + w_m
                  yD     = yD + y_m * w_m
                  y_star = y_star + ((bio_y0**2) / y_m) * &
                           (1.0d0 - exp(-(y_m / bio_y0)**2)) * w_m
               end do

               if (norm_y > 0.0d0) then
                  yD     = yD / norm_y
                  y_star = y_star / norm_y
               end if

               zD      = (0.204d0 * yD)     / (WATER_RHO * (bio_domain_d**2))
               zD_star = (0.204d0 * y_star) / (WATER_RHO * (bio_domain_d**2))
            end if

            alpha_alpha = alpha_0 + beta_x * zD_star

            !iso-dose survival and RBE at uniform D_target (radiation quality comparison)
            ln_s = alpha_alpha * D_target + beta_x * D_target**2
            surv = exp(-ln_s)

            if (beta_x > 1.0d-15) then
                det = alpha_x**2 + 4.0d0 * beta_x * ln_s
                if (det >= 0.0d0) then
                    D_xray = (-alpha_x + sqrt(det)) / (2.0d0 * beta_x)
                    rbe = D_xray / D_target
                else
                    rbe = 1.0d0
                end if
            else if (alpha_x > 1.0d-15) then
                rbe = (ln_s / alpha_x) / D_target
            else
                rbe = 1.0d0
            end if

            !cell-specific survival using cell's scaled nuclear dose D_i and alpha_i
            ln_s_cell = alpha_alpha * D_scaled + beta_x * D_scaled**2
            surv_cell = exp(-ln_s_cell)

            arr_zF(i)          = zF
            arr_zD(i)          = zD
            arr_let_D(i)       = let_D
            arr_lambda(i)      = lambda
            arr_p0(i)          = p0
            arr_surv_iso(i)    = surv
            arr_rbe(i)         = rbe
            arr_yD(i)          = yD
            arr_y_star(i)      = y_star
            arr_zD_nuc(i)      = zD_nuc
            arr_p1(i)          = p1
            arr_hit_frac(i)    = hit_frac
            arr_hits_per_gy(i) = hits_per_gy
            arr_alpha_mkm(i)   = alpha_alpha
            arr_surv_cell(i)   = surv_cell
        else
            !unhit cell: D_i = 0 -> S_i = 1.0 (included in S_pop)
            arr_surv_cell(i) = 1.0d0
        end if
    end do

    !population surviving fraction across all N modeled cells
    s_pop = sum(arr_surv_cell) / real(num_cells, 8)

    open(91, file=trim(out_dir)//'/radiobiology_rbe.dat', status='replace')
    write(91, '("# Target Mean Dose = ", F5.2, " Gy | X-ray: a_X=", F6.3, ", b=", F6.3, ", y_DX=", F6.2, " -> a_0=", F7.4, " | MKM Water (d=", F6.3, " um, y0=", F6.1, " keV/um)")') &
        bio_target_dose, bio_alpha_x, bio_beta_x, bio_yd_x, alpha_0, bio_domain_d, bio_y0
    write(91, '("# Mean_Nuc_Dose_Per_Src(Gy) = ", ES13.5, " | Population_Surv_Frac (S_pop) = ", ES13.5)') &
        D_mean_nuc, s_pop
    write(91, '(A)') "# Cell_ID  z_F(Gy)      z_1D(Gy)     LET_D_w(keV/um) Mean_Hits    Prob_0_Hits  Surv_Frac    RBE          y_D(keV/um)  y_star(keV/um) z_1D_nuc(Gy) Prob_1_Hit   Hit_Frac     Hits_per_Gy  alpha_MKM    D_scaled(Gy) Surv_Cell"

    do i = 1, num_cells
        write(91, '(I8, 16ES13.4)') i, &
            arr_zF(i), arr_zD(i), arr_let_D(i), arr_lambda(i), arr_p0(i), &
            arr_surv_iso(i), arr_rbe(i), arr_yD(i), arr_y_star(i), &
            arr_zD_nuc(i), arr_p1(i), arr_hit_frac(i), arr_hits_per_gy(i), &
            arr_alpha_mkm(i), arr_d_scaled(i), arr_surv_cell(i)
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

    deallocate(cell_ydy, d_nuc_cell)
    deallocate(arr_zF, arr_zD, arr_let_D, arr_lambda, arr_p0, arr_surv_iso)
    deallocate(arr_rbe, arr_yD, arr_y_star, arr_zD_nuc, arr_p1, arr_hit_frac)
    deallocate(arr_hits_per_gy, arr_alpha_mkm, arr_d_scaled, arr_surv_cell)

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

    print '(A, F7.4, A, ES12.4)', ">> MKM derived alpha_0 = ", alpha_0, " Gy^-1 | S_pop = ", s_pop
    print *, ">> microdosimetry results generated in: ", trim(out_dir)
  end subroutine write_tallies

end module tally_mod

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
module cac_sed
  use types_mod
  implicit none

contains

  !cac sed water y*d(y|e) lookup table
  subroutine cac_sed_db()
    integer, parameter :: ne_pts = 60
    integer, parameter :: ny_pts = 200
    integer, parameter :: nb_in = 80
    integer, parameter :: nb_out = 80
    integer, parameter :: nr_norm = 256
    integer, parameter :: nr_loc = 48
    real(8), parameter :: pi = 3.14159265358979323846d0
    real(8), parameter :: m_alpha_u = 4.001506d0
    real(8), parameter :: m_u_mev = 931.494d0
    real(8), parameter :: me_c2_kev = 510.99895d0
    real(8), parameter :: bohr_w_kev2_um = 34.840d0 !0.156915 * 4 * (10/18.01528) * 1.0 * 100
    real(8), parameter :: w_ion_kev = 0.025d0       !water single event threshold
    real(8), parameter :: i_pot_kev = 0.010d0       !whk ionization parameter (10 ev)
    real(8), parameter :: k_whk_um = 0.06d0         !6e-6 g/cm^2/kev^alpha in liquid water
    real(8), parameter :: b_whk_um = 1.0d-4         !whk correction inner cutoff (0.1 nm)
    real(8), parameter :: r_min_grid = 1.0d-5       !min track radius (0.01 nm)
    real(8), parameter :: y_min_grid = 1.0d-2       !kev/um
    real(8), parameter :: y_max_grid = 1.0d4        !kev/um
    real(8), parameter :: e_min_grid = 1.0d-2       !mev
    integer :: k
    integer :: m
    integer :: j
    integer :: idx1
    real(8) :: e_max_grid
    real(8) :: dln_e
    real(8) :: dln_y
    real(8) :: r_d
    real(8) :: l_mean
    real(8) :: e_k
    real(8) :: e_kev
    real(8) :: f_int
    real(8) :: let_w
    real(8) :: e_nuc
    real(8) :: gamma_r
    real(8) :: beta_r
    real(8) :: t_max_kev
    real(8) :: delta2
    real(8) :: alpha_e
    real(8) :: theta_um
    real(8) :: r_max
    real(8) :: dln_r
    real(8) :: norm_rdd
    real(8) :: a_whk
    real(8) :: c_whk
    real(8) :: rv
    real(8) :: u_lo
    real(8) :: u_hi
    real(8) :: u_mid
    real(8) :: t_min
    real(8) :: dln_t
    real(8) :: t_lo
    real(8) :: t_hi
    real(8) :: b_lo
    real(8) :: b_hi
    real(8) :: b_val
    real(8) :: w_b
    real(8) :: eps_bar
    real(8) :: norm
    real(8) :: z_eff
    real(8) :: bohr_eff
    real(8) :: e_cut_d
    real(8) :: f_rest
    real(8) :: rdd_scale
    real(8) :: c_whk_fac
    real(8) :: d2_val
    real(8), allocatable :: lny_lo(:)
    real(8), allocatable :: lny_hi(:)
    !validating eq from whk using protons since in their fig 1 is for protons
    !integer :: iu_val, ie_v, ir_v
    !integer, parameter :: nr_val = 200
    !real(8), parameter :: e_val_list(5) = (/ 1.0d0, 10.0d0, 20.0d0, 50.0d0, 100.0d0 /)
    !real(8), parameter :: c_whk_gy_um2 = 1.369d-7 / (2.0d0 * pi) * 1.0d4
    !real(8), parameter :: z_ion_val    = 1.0d0
    !real(8), parameter :: m_ion_mev    = 938.272088d0
    !real(8) :: e_v, gam_v, bet_v, zstar_v, wmax_v, alp_v, tmax_um_v
    !real(8) :: a_v, c_v, r_lo_v, r_hi_v, dlnr_v, t_um_v, frac_v
    !real(8) :: d1_gy_v, k_v, u_v, d2_gy_v
    !temp vars for olko fig 8a and fig 9 validation
    !integer :: iy
    !real(8) :: norm_dir, y_f_inv, y_f, j_f, y_val, ydy_val, f1_y, j_val, f1_j

    if (bio_domain_d <= 0.0d0) then
       print *, "Error: bio_domain_d must be > 0 for cac_sed"
       stop 1
    end if

    if (bio_domain_d < 0.01d0) then
       print *, "  >> warning: bio_domain_d < 0.01 um (10 nm) is below validated continuum range"
    end if

    !works on user def bio dom and hard coded grid points
    sed_domain_d = bio_domain_d
    sed_ne = ne_pts
    sed_ny = ny_pts

    if (allocated(sed_e)) deallocate(sed_e)
    if (allocated(sed_y_mid)) deallocate(sed_y_mid)
    if (allocated(sed_dln_y)) deallocate(sed_dln_y)
    if (allocated(sed_ydy)) deallocate(sed_ydy)

    !alloc arrs
    allocate(sed_e(sed_ne))
    allocate(sed_y_mid(sed_ny))
    allocate(sed_dln_y(sed_ny))
    allocate(sed_ydy(sed_ny, sed_ne))
    allocate(lny_lo(sed_ny))
    allocate(lny_hi(sed_ny))

    sed_ydy = 0.0d0

    !log space alpha energy grid, in mev unit
    e_max_grid = max(15.0d0, src_e0 * 1.1d0)
    dln_e = log(e_max_grid / e_min_grid) / real(sed_ne - 1, 8)

    do k = 1, sed_ne
       sed_e(k) = e_min_grid * exp(real(k - 1, 8) * dln_e)
    end do

    !log space lineal energy grid kev/um
    dln_y = log(y_max_grid / y_min_grid) / real(sed_ny, 8)

    do m = 1, sed_ny
       lny_lo(m) = log(y_min_grid) + real(m - 1, 8) * dln_y
       lny_hi(m) = log(y_min_grid) + real(m, 8) * dln_y

       !this midpoint i used for y_d calc
       sed_y_mid(m) = exp(0.5d0 * (lny_lo(m) + lny_hi(m)))
       sed_dln_y(m) = dln_y
    end do

    !radius of bio dom from biodom diam
    r_d = 0.5d0 * bio_domain_d

    !mean chord length of sphere (4/3)r --> (2/3)d
    l_mean = (2.0d0 / 3.0d0) * bio_domain_d

    !theta_um is range of an electron of energy w = i, taken from eq 5 of whk 1986
    theta_um = k_whk_um * (i_pot_kev ** 1.079d0)

    print *, "  >>>>> CAC SED: building internal water y*d(y) table..."

    do k = 1, sed_ne
       e_k = sed_e(k)

       !interp water dedx from stp_water (mev/cm -> kev/um)
       e_kev = e_k * 1000.0d0
       idx1 = min(max(int(e_kev), 1), e_grid_max - 1)
       f_int = min(max(e_kev - real(idx1, 8), 0.0d0), 1.0d0)
       let_w = ((1.0d0 - f_int) * stp_water(idx1) + f_int * stp_water(idx1 + 1)) * 0.1d0
       if (let_w <= 1.0d-12) cycle

       !relativis kinematic for alpha part
       e_nuc = e_k / m_alpha_u
       gamma_r = 1.0d0 + e_nuc / m_u_mev !lorentz fac
       beta_r = sqrt(max(1.0d-12, 1.0d0 - 1.0d0 / (gamma_r * gamma_r)))

       !kinematically limited max delta-ray energy from whk eq 6
       t_max_kev = 2.0d0 * me_c2_kev * (beta_r * beta_r) * (gamma_r * gamma_r)

       !barkas effective charge from whk eq 10
       z_eff = 2.0d0 * (1.0d0 - exp(-125.0d0 * beta_r * (2.0d0 ** (-2.0d0 / 3.0d0))))

       !scale bohr straggling by (z_eff/z)^2
       bohr_eff = bohr_w_kev2_um * (0.5d0 * z_eff) ** 2

       !whk eq 8 and eq 12.1 velocity-dependent params
       if (beta_r < 0.03d0) then
          alpha_e = 1.079d0
          a_whk = 8.0d0 * (beta_r ** (1.0d0 / 3.0d0))
       else
          alpha_e = 1.667d0
          a_whk = 19.0d0 * (beta_r ** (1.0d0 / 3.0d0))
       end if

       !site-restricted bohr straggling param delta2 (icru 36 / kellerer)
       e_cut_d = (bio_domain_d / k_whk_um) ** (1.0d0 / alpha_e)
       f_rest = min(1.0d0, e_cut_d / max(1.0d-12, t_max_kev))
       delta2 = max(w_ion_kev, min(bohr_eff / let_w, max(w_ion_kev, t_max_kev)) * f_rest)

       !whk eq 7 max delta-ray range t = k*w^alpha, floored at theta_um
       r_max = max(theta_um, k_whk_um * (t_max_kev ** alpha_e))

       !whk eq 12.1 correction scale c (nm -> um)
       c_whk = 1.5d-3 + 5.0d-3 * beta_r

       !whk eq 1 prefactor in kev/um^3 (converts n*e^4/(m*c^2) from erg/cm to kev/um)
       c_whk_fac = ((1.369d-7 / (2.0d0 * pi)) / 1.602176634d-9 * 1.0d-4) * &
                   ((z_eff * z_eff) / (alpha_e * (beta_r * beta_r)))

       !normalize whk radial dose profile on fine log grid: 2*pi*int d2*r*dr = let_w
       dln_r = log(r_max / r_min_grid) / real(nr_norm, 8)
       norm_rdd = 0.0d0

       do j = 1, nr_norm
          rv = r_min_grid * exp((real(j, 8) - 0.5d0) * dln_r)
          d2_val = sed_whk_d2(rv, c_whk_fac, alpha_e, theta_um, r_max, b_whk_um, a_whk, c_whk)
          norm_rdd = norm_rdd + 2.0d0 * pi * d2_val * (rv * rv) * dln_r
       end do

       if (norm_rdd <= 1.0d-30) cycle
       rdd_scale = let_w / norm_rdd

       !direct traversals -> b in [0, r_d] using u = sqrt(1 - (b/r_d)^2)
       do j = 1, nb_in
          u_lo = real(j - 1, 8) / real(nb_in, 8)
          u_hi = real(j, 8) / real(nb_in, 8)
          u_mid = 0.5d0 * (u_lo + u_hi)

          b_val = r_d * sqrt(max(0.0d0, 1.0d0 - u_mid * u_mid))
          w_b = pi * r_d * r_d * (u_hi * u_hi - u_lo * u_lo) !chord area weight, t(j) in olko

          eps_bar = sed_mean_eps(b_val, r_d, r_min_grid, r_max, nr_loc, &
                                 c_whk_fac, alpha_e, theta_um, b_whk_um, a_whk, c_whk, rdd_scale)

          call sed_strag_bin(eps_bar, w_b, l_mean, delta2, w_ion_kev, &
                             lny_lo, lny_hi, sed_ny, sed_ydy(:, k))
       end do

       !indirect delta-ray hits -> b in (r_d, r_d + r_max]
       t_min = min(1.0d-4 * r_max, 0.02d0 * r_d)
       dln_t = log(r_max / t_min) / real(nb_out, 8)

       do j = 1, nb_out + 1
          if (j == 1) then
             t_lo = 0.0d0
          else
             t_lo = t_min * exp(real(j - 2, 8) * dln_t)
          end if
          t_hi = t_min * exp(real(j - 1, 8) * dln_t)

          b_lo = r_d + t_lo
          b_hi = r_d + t_hi
          b_val = 0.5d0 * (b_lo + b_hi)
          w_b = pi * (b_hi * b_hi - b_lo * b_lo)

          eps_bar = sed_mean_eps(b_val, r_d, r_min_grid, r_max, nr_loc, &
                                 c_whk_fac, alpha_e, theta_um, b_whk_um, a_whk, c_whk, rdd_scale)

          call sed_strag_bin(eps_bar, w_b, l_mean, delta2, w_ion_kev, &
                             lny_lo, lny_hi, sed_ny, sed_ydy(:, k))
       end do

       !convert bin integrals to y*d(y) and normalize: integral [y*d(y)] d(ln y) = 1
       sed_ydy(:, k) = sed_ydy(:, k) / sed_dln_y(:)
       norm = sum(sed_ydy(:, k) * sed_dln_y(:))
       if (norm > 0.0d0) sed_ydy(:, k) = sed_ydy(:, k) / norm
    end do

    deallocate(lny_lo, lny_hi)
    print *, ">> internal water y*d(y) table ready."
  end subroutine cac_sed_db
  !********************************************************

  !whk eq 1 and eq 11 12 radial dose profile d2(r) in kev/um^3 (no scaled)
  pure function sed_whk_d2(rv, c_whk_fac, alpha_e, theta_um, r_max, &
                           b_whk_um, a_whk, c_whk) result(d2_val)
    real(8), intent(in) :: rv
    real(8), intent(in) :: c_whk_fac
    real(8), intent(in) :: alpha_e
    real(8), intent(in) :: theta_um
    real(8), intent(in) :: r_max
    real(8), intent(in) :: b_whk_um
    real(8), intent(in) :: a_whk
    real(8), intent(in) :: c_whk
    real(8) :: d2_val
    real(8) :: term
    real(8) :: d1_val
    real(8) :: u_whk
    real(8) :: k_corr

   term = max(0.0d0, 1.0d0 - (rv + theta_um) / (r_max + theta_um))

    d1_val = c_whk_fac * ((term ** (1.0d0 / alpha_e)) / (rv * (rv + theta_um)))

    if (rv > b_whk_um) then
       
       u_whk = (rv - b_whk_um) / c_whk !whk eq 12.1 (t-b)/c
       k_corr = a_whk * u_whk * exp(-u_whk) !whk eq 12.1 k(t)

    else
       k_corr = 0.0d0 !whk eq 12.2

    end if

    d2_val = d1_val * (1.0d0 + k_corr)

    !print*, d2_val
    !pause
    
  end function sed_whk_d2
  !********************************************************

  !angular integral of sphere chord along ring of radius r
  pure function sed_ring_chord(r_val, b_val, r_d) result(res)
    real(8), intent(in) :: r_val
    real(8), intent(in) :: b_val
    real(8), intent(in) :: r_d
    real(8) :: res
    integer, parameter :: nphi = 64 !16
    real(8), parameter :: pi = 3.14159265358979323846d0
    integer :: i
    real(8) :: a_val
    real(8) :: four_br
    real(8) :: phi
    real(8) :: s_half
    real(8) :: sum_v
    real(8) :: s0_sq
    real(8) :: s0
    real(8) :: theta
    real(8) :: st
    real(8) :: ct
    real(8) :: denom

    if (abs(r_val - b_val) >= r_d) then
       res = 0.0d0
       return
    end if

    a_val = max(0.0d0, r_d * r_d - (r_val - b_val) * (r_val - b_val))
    
    four_br = 4.0d0 * b_val * r_val
    sum_v = 0.0d0

    if (r_val + b_val <= r_d) then
       
       !full ring inside sphere
       do i = 1, nphi
          phi = (real(i, 8) - 0.5d0) * (pi / real(nphi, 8))
          s_half = sin(0.5d0 * phi)
          sum_v = sum_v + sqrt(max(0.0d0, a_val - four_br * s_half * s_half))
       end do
       res = 4.0d0 * (pi / real(nphi, 8)) * sum_v
    else
       !partial ring intersection, sin(phi/2) = s0 * sin(theta) removes edge singularity
       s0_sq = min(1.0d0, a_val / max(1.0d-30, four_br))
       s0 = sqrt(s0_sq)


       do i = 1, nphi
          
          !close to pi/2, i shifted from 16 pts to 64 pts
          theta = (real(i, 8) - 0.5d0) * (0.5d0 * pi / real(nphi, 8))
          st = sin(theta)
          ct = cos(theta)
          denom = sqrt(max(1.0d-15, 1.0d0 - s0_sq * st * st))
          sum_v = sum_v + (ct * ct) / denom
       end do

     res = 8.0d0 * s0 * sqrt(a_val) * (0.5d0 * pi / real(nphi, 8)) * sum_v
       
    end if
  end function sed_ring_chord
  !********************************************************

  !integrate normalized whk radial dose over local sphere overlap [b-r_d, b+r_d]
  pure function sed_mean_eps(b_val, r_d, r_min_grid, r_max, nr_loc, &
                             c_whk_fac, alpha_e, theta_um, b_whk_um, &
                             a_whk, c_whk, rdd_scale) result(eps)
    real(8), intent(in) :: b_val
    real(8), intent(in) :: r_d
    real(8), intent(in) :: r_min_grid
    real(8), intent(in) :: r_max
    integer, intent(in) :: nr_loc
    real(8), intent(in) :: c_whk_fac
    real(8), intent(in) :: alpha_e
    real(8), intent(in) :: theta_um
    real(8), intent(in) :: b_whk_um
    real(8), intent(in) :: a_whk
    real(8), intent(in) :: c_whk
    real(8), intent(in) :: rdd_scale
    real(8) :: eps
    integer :: j
    real(8) :: r_lo
    real(8) :: r_hi
    real(8) :: dln_loc
    real(8) :: dr_loc
    real(8) :: r_val
    real(8) :: d2_val
    real(8) :: w_r
    real(8) :: iphi

    r_lo = max(r_min_grid, b_val - r_d)
    r_hi = min(r_max, b_val + r_d)
    if (r_hi <= r_lo) then
       eps = 0.0d0
       return
    end if

    eps = 0.0d0
    if (r_hi > 2.0d0 * r_lo) then
       !log-spaced overlap for direct or near-axis hits
       dln_loc = log(r_hi / r_lo) / real(nr_loc, 8)
       
       do j = 1, nr_loc
          r_val = r_lo * exp((real(j, 8) - 0.5d0) * dln_loc)
          d2_val = sed_whk_d2(r_val, c_whk_fac, alpha_e, theta_um, r_max, b_whk_um, a_whk, c_whk)
          w_r = rdd_scale * d2_val * (r_val * r_val) * dln_loc
          iphi = sed_ring_chord(r_val, b_val, r_d)
          eps = eps + w_r * iphi
       end do
       
    else
       !linear-spaced overlap for far indirect hits where r_hi - r_lo << b
       dr_loc = (r_hi - r_lo) / real(nr_loc, 8)

       
       do j = 1, nr_loc
          r_val = r_lo + (real(j, 8) - 0.5d0) * dr_loc
          d2_val = sed_whk_d2(r_val, c_whk_fac, alpha_e, theta_um, r_max, b_whk_um, a_whk, c_whk)
          w_r = rdd_scale * d2_val * r_val * dr_loc
          iphi = sed_ring_chord(r_val, b_val, r_d)
          eps = eps + w_r * iphi
       end do

       
    end if
    
  end function sed_mean_eps
  !********************************************************

  !bin-integrated log-normal straggling contribution to y*d(y)
  pure subroutine sed_strag_bin(eps_bar, w_b, l_mean, delta2, eps_floor, &
                                lny_lo, lny_hi, ny, col_out)
    real(8), intent(in) :: eps_bar
    real(8), intent(in) :: w_b
    real(8), intent(in) :: l_mean
    real(8), intent(in) :: delta2
    real(8), intent(in) :: eps_floor
    integer, intent(in) :: ny
    real(8), intent(in) :: lny_lo(ny)
    real(8), intent(in) :: lny_hi(ny)
    real(8), intent(inout) :: col_out(ny)
    integer :: m
    real(8) :: eps_cond
    real(8) :: y_bar
    real(8) :: y_cond
    real(8) :: var_y
    real(8) :: s_sq
    real(8) :: s_val
    real(8) :: m1
    real(8) :: dose_w
    real(8) :: inv_s2
    real(8) :: lny_c
    real(8) :: z_lo
    real(8) :: z_hi
    real(8) :: frac

    if (eps_bar <= 1.0d-15 .or. w_b <= 0.0d0) return

    !dose weight uses exact mean imparted energy, conditional event energy uses water threshold
    eps_cond = max(eps_bar, eps_floor)
    
    y_bar = eps_bar / l_mean

    y_cond = eps_cond / l_mean

    dose_w = w_b * y_bar

    var_y = (delta2 / l_mean) * y_cond

    s_sq = log(1.0d0 + var_y / (y_cond * y_cond))


    s_val = sqrt(max(0.0d0, s_sq))

    if (s_val < 1.0d-7) then

       lny_c = log(y_cond)

       do m = 1, ny

          if (lny_c >= lny_lo(m) .and. lny_c < lny_hi(m)) then

             col_out(m) = col_out(m) + dose_w
             exit

          end if

       end do

       return

    end if

    m1 = log(y_cond) + 0.5d0 * s_sq

    inv_s2 = 1.0d0 / (s_val * sqrt(2.0d0))

    do m = 1, ny
       if (lny_hi(m) < m1 - 6.0d0 * s_val) cycle

       if (lny_lo(m) > m1 + 6.0d0 * s_val) exit

       z_lo = (lny_lo(m) - m1) * inv_s2

       z_hi = (lny_hi(m) - m1) * inv_s2

       frac = 0.5d0 * (erf(z_hi) - erf(z_lo))

       if (frac > 0.0d0) col_out(m) = col_out(m) + dose_w * frac

    end do

  end subroutine sed_strag_bin

end module cac_sed

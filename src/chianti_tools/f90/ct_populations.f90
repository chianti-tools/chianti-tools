! Optional chianti-tools Fortran90 population/diagnostic backend.
!
! This module follows the same public C ABI idea as ct_populations.cpp.  It is
! not a direct copy of the historical EQUIB source; it is a compact modern
! Fortran implementation of the same statistical-equilibrium workflow so it can
! be loaded from Python via ctypes.

module ct_populations_f90_mod
  use iso_c_binding
  implicit none
  real(c_double), parameter :: tiny = 1.0d-300
  real(c_double), parameter :: coll_coeff = 8.629d-6
  real(c_double), parameter :: cm_to_k = 1.438776877d0
contains

  pure integer function idx(i, j, n) result(k)
    integer(c_int), intent(in) :: i, j, n
    k = (i - 1) * n + j
  end function idx

  subroutine clean_population(n, x, status)
    integer(c_int), intent(in) :: n
    real(c_double), intent(inout) :: x(n)
    integer(c_int), intent(out) :: status
    integer :: i
    real(c_double) :: s
    s = 0.0d0
    do i = 1, n
       if (.not. ieee_is_finite_local(x(i))) x(i) = 0.0d0
       if (x(i) < 0.0d0 .and. x(i) > -1.0d-14) x(i) = 0.0d0
       if (x(i) < 0.0d0) x(i) = 0.0d0
       s = s + x(i)
    end do
    if (.not. (s > 0.0d0) .or. .not. ieee_is_finite_local(s)) then
       status = 3
       return
    end if
    do i = 1, n
       x(i) = x(i) / s
    end do
    status = 0
  end subroutine clean_population

  pure logical function ieee_is_finite_local(x) result(ok)
    real(c_double), intent(in) :: x
    ok = (x == x) .and. (abs(x) < huge(x))
  end function ieee_is_finite_local

  integer(c_int) function solve_pop_from_flat(nlevel, rates, populations) bind(C, name="ct_f90_solve_populations_from_rates")
    integer(c_int), value, intent(in) :: nlevel
    real(c_double), intent(in) :: rates(*)
    real(c_double), intent(out) :: populations(*)
    integer :: n, i, j, k, pivot, status
    real(c_double), allocatable :: a(:,:), b(:), x(:)
    real(c_double) :: out_sum, max_abs, val, diag, factor, rhs, tmp

    if (nlevel <= 0) then
       solve_pop_from_flat = 1
       return
    end if
    n = nlevel
    allocate(a(n,n), b(n), x(n))
    a = 0.0d0
    b = 0.0d0
    x = 0.0d0

    do i = 1, n
       out_sum = 0.0d0
       do j = 1, n
          out_sum = out_sum + rates(idx(i,j,n))
       end do
       a(i,i) = -out_sum
       do j = 1, n
          if (j /= i) a(i,j) = rates(idx(j,i,n))
       end do
    end do
    do j = 1, n
       a(n,j) = 1.0d0
    end do
    b(n) = 1.0d0

    do k = 1, n
       pivot = k
       max_abs = abs(a(k,k))
       do i = k + 1, n
          val = abs(a(i,k))
          if (val > max_abs) then
             max_abs = val
             pivot = i
          end if
       end do
       if (.not. ieee_is_finite_local(max_abs) .or. max_abs < tiny) then
          solve_pop_from_flat = 2
          deallocate(a,b,x)
          return
       end if
       if (pivot /= k) then
          do j = k, n
             tmp = a(k,j)
             a(k,j) = a(pivot,j)
             a(pivot,j) = tmp
          end do
          tmp = b(k)
          b(k) = b(pivot)
          b(pivot) = tmp
       end if
       diag = a(k,k)
       do i = k + 1, n
          factor = a(i,k) / diag
          if (factor == 0.0d0) cycle
          a(i,k) = 0.0d0
          do j = k + 1, n
             a(i,j) = a(i,j) - factor * a(k,j)
          end do
          b(i) = b(i) - factor * b(k)
       end do
    end do

    do i = n, 1, -1
       rhs = b(i)
       do j = i + 1, n
          rhs = rhs - a(i,j) * x(j)
       end do
       diag = a(i,i)
       if (.not. ieee_is_finite_local(diag) .or. abs(diag) < tiny) then
          solve_pop_from_flat = 2
          deallocate(a,b,x)
          return
       end if
       x(i) = rhs / diag
    end do

    call clean_population(n, x, status)
    if (status /= 0) then
       solve_pop_from_flat = status
       deallocate(a,b,x)
       return
    end if
    do i = 1, n
       populations(i) = x(i)
    end do
    solve_pop_from_flat = 0
    deallocate(a,b,x)
  end function solve_pop_from_flat


  integer(c_int) function solve_pop_from_flat_work(nlevel, rates, populations, a, b, x) result(status_code)
    integer(c_int), intent(in) :: nlevel
    real(c_double), intent(in) :: rates(*)
    real(c_double), intent(out) :: populations(*)
    real(c_double), intent(inout) :: a(nlevel,nlevel), b(nlevel), x(nlevel)
    integer :: n, i, j, k, pivot, status
    real(c_double) :: out_sum, max_abs, val, diag, factor, rhs, tmp

    if (nlevel <= 0) then
       status_code = 1
       return
    end if
    n = nlevel
    a = 0.0d0
    b = 0.0d0
    x = 0.0d0

    do i = 1, n
       out_sum = 0.0d0
       do j = 1, n
          out_sum = out_sum + rates(idx(i,j,n))
       end do
       a(i,i) = -out_sum
       do j = 1, n
          if (j /= i) a(i,j) = rates(idx(j,i,n))
       end do
    end do
    do j = 1, n
       a(n,j) = 1.0d0
    end do
    b(n) = 1.0d0

    do k = 1, n
       pivot = k
       max_abs = abs(a(k,k))
       do i = k + 1, n
          val = abs(a(i,k))
          if (val > max_abs) then
             max_abs = val
             pivot = i
          end if
       end do
       if (.not. ieee_is_finite_local(max_abs) .or. max_abs < tiny) then
          status_code = 2
          return
       end if
       if (pivot /= k) then
          do j = k, n
             tmp = a(k,j); a(k,j) = a(pivot,j); a(pivot,j) = tmp
          end do
          tmp = b(k); b(k) = b(pivot); b(pivot) = tmp
       end if
       diag = a(k,k)
       do i = k + 1, n
          factor = a(i,k) / diag
          if (factor == 0.0d0) cycle
          a(i,k) = 0.0d0
          do j = k + 1, n
             a(i,j) = a(i,j) - factor * a(k,j)
          end do
          b(i) = b(i) - factor * b(k)
       end do
    end do

    do i = n, 1, -1
       rhs = b(i)
       do j = i + 1, n
          rhs = rhs - a(i,j) * x(j)
       end do
       diag = a(i,i)
       if (.not. ieee_is_finite_local(diag) .or. abs(diag) < tiny) then
          status_code = 2
          return
       end if
       x(i) = rhs / diag
    end do

    call clean_population(n, x, status)
    if (status /= 0) then
       status_code = status
       return
    end if
    do i = 1, n
       populations(i) = x(i)
    end do
    status_code = 0
  end function solve_pop_from_flat_work

  real(c_double) function eval_density_ratio(n, radiative_rates, coll_rates_per_density, num_coeff, den_coeff, density, status) result(ratio)
    integer(c_int), intent(in) :: n
    real(c_double), intent(in) :: radiative_rates(*), coll_rates_per_density(*), num_coeff(*), den_coeff(*)
    real(c_double), intent(in) :: density
    integer(c_int), intent(out) :: status
    real(c_double), allocatable :: rates(:), pop(:)
    real(c_double) :: num, den
    integer :: i, nn
    nn = n * n
    allocate(rates(nn), pop(n))
    do i = 1, nn
       rates(i) = radiative_rates(i) + density * coll_rates_per_density(i)
    end do
    status = solve_pop_from_flat(n, rates, pop)
    if (status /= 0) then
       ratio = ieee_nan_local()
       deallocate(rates,pop)
       return
    end if
    num = 0.0d0
    den = 0.0d0
    do i = 1, n
       num = num + pop(i) * num_coeff(i)
       den = den + pop(i) * den_coeff(i)
    end do
    if (.not. (den > 0.0d0) .or. .not. ieee_is_finite_local(num) .or. .not. ieee_is_finite_local(den)) then
       status = 4
       ratio = ieee_nan_local()
    else
       ratio = num / den
       status = 0
    end if
    deallocate(rates,pop)
  end function eval_density_ratio

  pure real(c_double) function ieee_nan_local() result(x)
    real(c_double) :: z
    z = 0.0d0
    x = z / z
  end function ieee_nan_local

  integer(c_int) function solve_density_equib(nlevel, radiative_rates, collisional_rates_per_density, numerator_coeff, denominator_coeff, &
       target_ratio, density_min, density_max, density_guess, n_sample, n_iter, out_density, out_ratio) &
       bind(C, name="ct_f90_solve_density_equib")
    integer(c_int), value, intent(in) :: nlevel, n_sample, n_iter
    real(c_double), intent(in) :: radiative_rates(*), collisional_rates_per_density(*), numerator_coeff(*), denominator_coeff(*)
    real(c_double), value, intent(in) :: target_ratio, density_min, density_max, density_guess
    real(c_double), intent(out) :: out_density, out_ratio
    integer :: n, ns, nit, it, m, k, nint, nnew, nroots, status
    real(c_double), allocatable :: ia(:), ib(:), na(:), nb(:), roots(:), xs(:), ys(:)
    real(c_double) :: loga, logb, frac, y, ay, best_x, best_abs, chosen, lg, dist, best_dist, ratio

    if (nlevel <= 0 .or. .not.(density_min > 0.0d0) .or. .not.(density_max > density_min) .or. .not.(target_ratio > 0.0d0)) then
       solve_density_equib = 1
       return
    end if
    n = nlevel
    ns = max(3, n_sample)
    nit = max(1, n_iter)
    allocate(ia(1024), ib(1024), na(1024), nb(1024), roots(4096), xs(ns), ys(ns))
    nint = 1
    ia(1) = density_min
    ib(1) = density_max
    nroots = 0
    best_x = ieee_nan_local()
    best_abs = huge(1.0d0)

    do it = 1, nit
       nnew = 0
       do m = 1, nint
          loga = log10(ia(m)); logb = log10(ib(m))
          do k = 1, ns
             frac = real(k - 1, c_double) / real(ns - 1, c_double)
             xs(k) = 10.0d0 ** (loga + frac * (logb - loga))
             ratio = eval_density_ratio(n, radiative_rates, collisional_rates_per_density, numerator_coeff, denominator_coeff, xs(k), status)
             y = ratio - target_ratio
             ys(k) = y
             if (status == 0 .and. ieee_is_finite_local(y)) then
                ay = abs(y)
                if (ay < best_abs) then
                   best_abs = ay; best_x = xs(k)
                end if
             end if
          end do
          do k = 1, ns - 1
             if (.not.(ieee_is_finite_local(ys(k)) .and. ieee_is_finite_local(ys(k+1)))) cycle
             if (ys(k) == 0.0d0) then
                nroots = nroots + 1; roots(nroots) = xs(k)
             else if (ys(k) * ys(k+1) <= 0.0d0) then
                nnew = nnew + 1
                if (nnew <= size(na)) then
                   na(nnew) = xs(k); nb(nnew) = xs(k+1)
                end if
             end if
          end do
       end do
       if (nnew == 0) exit
       nint = min(nnew, size(ia))
       ia(1:nint) = na(1:nint); ib(1:nint) = nb(1:nint)
    end do
    do m = 1, nint
       nroots = nroots + 1
       if (nroots <= size(roots)) roots(nroots) = sqrt(ia(m) * ib(m))
    end do
    chosen = best_x
    if (nroots > 0) then
       chosen = roots(1)
       if (density_guess > 0.0d0 .and. ieee_is_finite_local(density_guess)) then
          lg = log10(density_guess); best_dist = huge(1.0d0)
          do k = 1, nroots
             if (.not.(roots(k) > 0.0d0) .or. .not.ieee_is_finite_local(roots(k))) cycle
             dist = abs(log10(roots(k)) - lg)
             if (dist < best_dist) then
                best_dist = dist; chosen = roots(k)
             end if
          end do
       end if
    end if
    if (.not.(chosen > 0.0d0) .or. .not.ieee_is_finite_local(chosen)) then
       solve_density_equib = 2
       deallocate(ia,ib,na,nb,roots,xs,ys)
       return
    end if
    ratio = eval_density_ratio(n, radiative_rates, collisional_rates_per_density, numerator_coeff, denominator_coeff, chosen, status)
    if (status /= 0 .or. .not.ieee_is_finite_local(ratio)) then
       solve_density_equib = 3
    else
       out_density = chosen; out_ratio = ratio; solve_density_equib = 0
    end if
    deallocate(ia,ib,na,nb,roots,xs,ys)
  end function solve_density_equib

  real(c_double) function interp_strength_logt(temperatures, strengths, n_temp, transition_index, temperature) result(ups)
    real(c_double), intent(in) :: temperatures(*), strengths(*)
    integer(c_int), intent(in) :: n_temp, transition_index
    real(c_double), intent(in) :: temperature
    integer :: i, first, last, prev, offset
    real(c_double) :: logt, x0, x1, y0, y1, frac
    if (n_temp <= 0 .or. .not.(temperature > 0.0d0)) then
       ups = 0.0d0; return
    end if
    offset = (transition_index - 1) * n_temp
    logt = log10(max(temperature, tiny))
    first = -1; last = -1
    do i = 1, n_temp
       if (temperatures(i) > 0.0d0 .and. ieee_is_finite_local(temperatures(i)) .and. ieee_is_finite_local(strengths(offset+i))) then
          if (first < 0) first = i
          last = i
       end if
    end do
    if (first < 0) then
       ups = 0.0d0; return
    end if
    if (first == last) then
       ups = strengths(offset+first); return
    end if
    x0 = log10(temperatures(first)); x1 = log10(temperatures(last))
    if (logt <= x0) then
       ups = strengths(offset+first); return
    end if
    if (logt >= x1) then
       ups = strengths(offset+last); return
    end if
    prev = first
    do i = first + 1, last
       if (.not.(temperatures(i) > 0.0d0 .and. ieee_is_finite_local(temperatures(i)) .and. ieee_is_finite_local(strengths(offset+i)))) cycle
       x0 = log10(temperatures(prev)); x1 = log10(temperatures(i))
       if (logt <= x1) then
          y0 = strengths(offset+prev); y1 = strengths(offset+i)
          if (x1 == x0) then
             ups = y0
          else
             frac = (logt - x0) / (x1 - x0)
             ups = y0 + frac * (y1 - y0)
          end if
          return
       end if
       prev = i
    end do
    ups = strengths(offset+last)
  end function interp_strength_logt


  real(c_double) function interp_strength_logt_meta(strengths, log_temperatures, n_temp, transition_index, first, last, logt) result(ups)
    real(c_double), intent(in) :: strengths(*), log_temperatures(*)
    integer(c_int), intent(in) :: n_temp, transition_index, first, last
    real(c_double), intent(in) :: logt
    integer :: i, prev, offset
    real(c_double) :: x0, x1, y0, y1, frac
    if (n_temp <= 0 .or. first < 1 .or. last < first) then
       ups = 0.0d0; return
    end if
    offset = (transition_index - 1) * n_temp
    if (first == last) then
       ups = strengths(offset+first); return
    end if
    x0 = log_temperatures(first); x1 = log_temperatures(last)
    if (.not.(ieee_is_finite_local(x0) .and. ieee_is_finite_local(x1))) then
       ups = 0.0d0; return
    end if
    if (logt <= x0) then
       ups = strengths(offset+first); return
    end if
    if (logt >= x1) then
       ups = strengths(offset+last); return
    end if
    prev = first
    do i = first + 1, last
       if (.not.(ieee_is_finite_local(log_temperatures(i)) .and. ieee_is_finite_local(strengths(offset+i)))) cycle
       x0 = log_temperatures(prev); x1 = log_temperatures(i)
       if (logt <= x1) then
          y0 = strengths(offset+prev); y1 = strengths(offset+i)
          if (x1 == x0) then
             ups = y0
          else
             frac = (logt - x0) / (x1 - x0)
             ups = y0 + frac * (y1 - y0)
          end if
          return
       end if
       prev = i
    end do
    ups = strengths(offset+last)
  end function interp_strength_logt_meta

  real(c_double) function eval_temperature_ratio(n, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, &
       temperatures, strengths, numerator_coeff, denominator_coeff, temperature, density, status) result(ratio)
    integer(c_int), intent(in) :: n, n_trans, n_temp
    real(c_double), intent(in) :: radiative_rates(*), level_g(*), level_energy_cm(*), temperatures(*), strengths(*), numerator_coeff(*), denominator_coeff(*)
    integer(c_int), intent(in) :: level1(*), level2(*)
    real(c_double), intent(in) :: temperature, density
    integer(c_int), intent(out) :: status
    real(c_double), allocatable :: rates(:), pop(:)
    real(c_double) :: sqrtT, ups, gl, gu, de_cm, de_over_k, boltz, q_lu, q_ul, num, den
    integer :: tr, lower, upper, li, ui, i, nn
    if (.not.(temperature > 0.0d0) .or. .not.(density >= 0.0d0)) then
       status = 1; ratio = ieee_nan_local(); return
    end if
    nn = n * n
    allocate(rates(nn), pop(n))
    do i = 1, nn
       rates(i) = radiative_rates(i)
    end do
    sqrtT = sqrt(max(temperature, tiny))
    do tr = 1, n_trans
       lower = level1(tr); upper = level2(tr)
       if (lower == upper) cycle
       if (lower > upper) then
          i = lower; lower = upper; upper = i
       end if
       if (lower < 1 .or. upper < 1 .or. lower > n .or. upper > n) cycle
       ups = interp_strength_logt(temperatures, strengths, n_temp, tr, temperature)
       if (.not.(ups > 0.0d0) .or. .not.ieee_is_finite_local(ups)) cycle
       li = lower; ui = upper
       gl = max(level_g(li), tiny); gu = max(level_g(ui), tiny)
       de_cm = max(level_energy_cm(ui) - level_energy_cm(li), 0.0d0)
       de_over_k = cm_to_k * de_cm
       if (de_over_k > 0.0d0) then
          boltz = exp(-de_over_k / temperature)
       else
          boltz = 1.0d0
       end if
       q_lu = coll_coeff * ups / (gl * sqrtT) * boltz
       q_ul = coll_coeff * ups / (gu * sqrtT)
       rates(idx(li,ui,n)) = rates(idx(li,ui,n)) + density * q_lu
       rates(idx(ui,li,n)) = rates(idx(ui,li,n)) + density * q_ul
    end do
    status = solve_pop_from_flat(n, rates, pop)
    if (status /= 0) then
       ratio = ieee_nan_local(); deallocate(rates,pop); return
    end if
    num = 0.0d0; den = 0.0d0
    do i = 1, n
       num = num + pop(i) * numerator_coeff(i)
       den = den + pop(i) * denominator_coeff(i)
    end do
    if (.not.(den > 0.0d0) .or. .not.ieee_is_finite_local(num) .or. .not.ieee_is_finite_local(den)) then
       status = 4; ratio = ieee_nan_local()
    else
       status = 0; ratio = num / den
    end if
    deallocate(rates,pop)
  end function eval_temperature_ratio



  real(c_double) function eval_temperature_emissivity(n, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, &
       temperatures, strengths, line_coeff, temperature, density, status) result(j_line)
    integer(c_int), intent(in) :: n, n_trans, n_temp
    real(c_double), intent(in) :: radiative_rates(*), level_g(*), level_energy_cm(*), temperatures(*), strengths(*), line_coeff(*)
    integer(c_int), intent(in) :: level1(*), level2(*)
    real(c_double), intent(in) :: temperature, density
    integer(c_int), intent(out) :: status
    real(c_double), allocatable :: rates(:), pop(:)
    real(c_double) :: sqrtT, ups, gl, gu, de_cm, de_over_k, boltz, q_lu, q_ul, line_power
    integer :: tr, lower, upper, li, ui, i, nn
    if (.not.(temperature > 0.0d0) .or. .not.(density > 0.0d0)) then
       status = 1; j_line = ieee_nan_local(); return
    end if
    nn = n * n
    allocate(rates(nn), pop(n))
    do i = 1, nn
       rates(i) = radiative_rates(i)
    end do
    sqrtT = sqrt(max(temperature, tiny))
    do tr = 1, n_trans
       lower = level1(tr); upper = level2(tr)
       if (lower == upper) cycle
       if (lower > upper) then
          i = lower; lower = upper; upper = i
       end if
       if (lower < 1 .or. upper < 1 .or. lower > n .or. upper > n) cycle
       ups = interp_strength_logt(temperatures, strengths, n_temp, tr, temperature)
       if (.not.(ups > 0.0d0) .or. .not.ieee_is_finite_local(ups)) cycle
       li = lower; ui = upper
       gl = max(level_g(li), tiny); gu = max(level_g(ui), tiny)
       de_cm = max(level_energy_cm(ui) - level_energy_cm(li), 0.0d0)
       de_over_k = cm_to_k * de_cm
       if (de_over_k > 0.0d0) then
          boltz = exp(-de_over_k / temperature)
       else
          boltz = 1.0d0
       end if
       q_lu = coll_coeff * ups / (gl * sqrtT) * boltz
       q_ul = coll_coeff * ups / (gu * sqrtT)
       rates(idx(li,ui,n)) = rates(idx(li,ui,n)) + density * q_lu
       rates(idx(ui,li,n)) = rates(idx(ui,li,n)) + density * q_ul
    end do
    status = solve_pop_from_flat(n, rates, pop)
    if (status /= 0) then
       j_line = ieee_nan_local(); deallocate(rates,pop); return
    end if
    line_power = 0.0d0
    do i = 1, n
       line_power = line_power + pop(i) * line_coeff(i)
    end do
    if (.not.(line_power > 0.0d0) .or. .not.ieee_is_finite_local(line_power)) then
       status = 4; j_line = ieee_nan_local()
    else
       status = 0; j_line = line_power / density
    end if
    deallocate(rates,pop)
  end function eval_temperature_emissivity

  integer(c_int) function solve_abundance(nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, &
       temperatures, strengths, line_coeff, temperature, density, line_hbeta_ratio, hbeta_emissivity, &
       out_abundance, out_line_emissivity) bind(C, name="ct_f90_solve_abundance")
    integer(c_int), value, intent(in) :: nlevel, n_trans, n_temp
    real(c_double), intent(in) :: radiative_rates(*), level_g(*), level_energy_cm(*), temperatures(*), strengths(*), line_coeff(*)
    integer(c_int), intent(in) :: level1(*), level2(*)
    real(c_double), value, intent(in) :: temperature, density, line_hbeta_ratio, hbeta_emissivity
    real(c_double), intent(out) :: out_abundance, out_line_emissivity
    integer(c_int) :: status
    real(c_double) :: j_line
    if (nlevel <= 0 .or. n_trans < 0 .or. n_temp <= 0 .or. .not.(temperature > 0.0d0) .or. &
        .not.(density > 0.0d0) .or. .not.(hbeta_emissivity > 0.0d0) .or. &
        .not.ieee_is_finite_local(line_hbeta_ratio) .or. .not.ieee_is_finite_local(hbeta_emissivity)) then
       solve_abundance = 1
       return
    end if
    j_line = eval_temperature_emissivity(nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, &
         temperatures, strengths, line_coeff, temperature, density, status)
    if (status /= 0 .or. .not.(j_line > 0.0d0) .or. .not.ieee_is_finite_local(j_line)) then
       solve_abundance = 2
       return
    end if
    out_line_emissivity = j_line
    out_abundance = line_hbeta_ratio * hbeta_emissivity / j_line
    if (.not.ieee_is_finite_local(out_abundance)) then
       solve_abundance = 3
       return
    end if
    solve_abundance = 0
  end function solve_abundance



  integer(c_int) function solve_abundance_mc(nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, &
       temperatures, strengths, line_coeff, temperature_samples, density_samples, line_flux_samples, hbeta_flux_samples, &
       hbeta_emissivity_samples, nsample, out_abundance_samples, out_line_emissivity_samples, out_failures) &
       bind(C, name="ct_f90_solve_abundance_mc")
    integer(c_int), value, intent(in) :: nlevel, n_trans, n_temp, nsample
    real(c_double), intent(in) :: radiative_rates(*), level_g(*), level_energy_cm(*), temperatures(*), strengths(*), line_coeff(*)
    integer(c_int), intent(in) :: level1(*), level2(*)
    real(c_double), intent(in) :: temperature_samples(*), density_samples(*), line_flux_samples(*), hbeta_flux_samples(*), hbeta_emissivity_samples(*)
    real(c_double), intent(out) :: out_abundance_samples(*), out_line_emissivity_samples(*)
    integer(c_int), intent(out) :: out_failures
    integer(c_int) :: i, j, tr, failures, status, lower, upper, li, ui, first, last, nmeta, nline, nn
    real(c_double) :: t, ne, lf, hb, jhb, j_line, abundance, sqrtT, inv_sqrtT, logt, ups, boltz, common, line_power
    real(c_double), allocatable :: rates(:), pop(:), a(:,:), b(:), x(:), log_temperatures(:)
    integer(c_int), allocatable :: meta_tr(:), meta_li(:), meta_ui(:), meta_first(:), meta_last(:), line_idx(:)
    real(c_double), allocatable :: meta_inv_gl(:), meta_inv_gu(:), meta_de_over_k(:), line_val(:)

    out_failures = 0_c_int
    if (nlevel <= 0 .or. n_trans < 0 .or. n_temp <= 0 .or. nsample < 0) then
       solve_abundance_mc = 1
       return
    end if
    nn = nlevel * nlevel
    allocate(rates(nn), pop(nlevel), a(nlevel,nlevel), b(nlevel), x(nlevel), log_temperatures(n_temp))
    allocate(meta_tr(max(1,n_trans)), meta_li(max(1,n_trans)), meta_ui(max(1,n_trans)), meta_first(max(1,n_trans)), meta_last(max(1,n_trans)))
    allocate(meta_inv_gl(max(1,n_trans)), meta_inv_gu(max(1,n_trans)), meta_de_over_k(max(1,n_trans)))
    allocate(line_idx(max(1,nlevel)), line_val(max(1,nlevel)))

    do i = 1, n_temp
       if (temperatures(i) > 0.0d0 .and. ieee_is_finite_local(temperatures(i))) then
          log_temperatures(i) = log10(temperatures(i))
       else
          log_temperatures(i) = ieee_nan_local()
       end if
    end do

    nmeta = 0_c_int
    do tr = 1, n_trans
       lower = level1(tr); upper = level2(tr)
       if (lower == upper) cycle
       if (lower > upper) then
          i = lower; lower = upper; upper = i
       end if
       if (lower < 1 .or. upper < 1 .or. lower > nlevel .or. upper > nlevel) cycle
       first = -1; last = -1
       do i = 1, n_temp
          if (temperatures(i) > 0.0d0 .and. ieee_is_finite_local(temperatures(i)) .and. ieee_is_finite_local(strengths((tr-1)*n_temp+i))) then
             if (first < 0) first = i
             last = i
          end if
       end do
       if (first < 0) cycle
       nmeta = nmeta + 1_c_int
       li = lower; ui = upper
       meta_tr(nmeta) = tr; meta_li(nmeta) = li; meta_ui(nmeta) = ui
       meta_first(nmeta) = first; meta_last(nmeta) = last
       meta_inv_gl(nmeta) = 1.0d0 / max(level_g(li), tiny)
       meta_inv_gu(nmeta) = 1.0d0 / max(level_g(ui), tiny)
       meta_de_over_k(nmeta) = cm_to_k * max(level_energy_cm(ui) - level_energy_cm(li), 0.0d0)
    end do

    nline = 0_c_int
    do i = 1, nlevel
       if (line_coeff(i) /= 0.0d0 .and. ieee_is_finite_local(line_coeff(i))) then
          nline = nline + 1_c_int
          line_idx(nline) = i
          line_val(nline) = line_coeff(i)
       end if
    end do

    failures = 0_c_int
    do i = 1, nsample
       t = temperature_samples(i); ne = density_samples(i); lf = line_flux_samples(i); hb = hbeta_flux_samples(i); jhb = hbeta_emissivity_samples(i)
       out_abundance_samples(i) = ieee_nan_local(); out_line_emissivity_samples(i) = ieee_nan_local()
       if (.not.(t > 0.0d0) .or. .not.(ne > 0.0d0) .or. .not.(hb > 0.0d0) .or. .not.(jhb > 0.0d0) .or. &
           .not.ieee_is_finite_local(t) .or. .not.ieee_is_finite_local(ne) .or. .not.ieee_is_finite_local(lf) .or. &
           .not.ieee_is_finite_local(hb) .or. .not.ieee_is_finite_local(jhb)) then
          failures = failures + 1_c_int; cycle
       end if
       do j = 1, nn
          rates(j) = radiative_rates(j)
       end do
       sqrtT = sqrt(max(t, tiny)); inv_sqrtT = 1.0d0 / sqrtT; logt = log10(max(t, tiny))
       do j = 1, nmeta
          ups = interp_strength_logt_meta(strengths, log_temperatures, n_temp, meta_tr(j), meta_first(j), meta_last(j), logt)
          if (.not.(ups > 0.0d0) .or. .not.ieee_is_finite_local(ups)) cycle
          if (meta_de_over_k(j) > 0.0d0) then
             boltz = exp(-meta_de_over_k(j) / t)
          else
             boltz = 1.0d0
          end if
          common = ne * coll_coeff * ups * inv_sqrtT
          rates(idx(meta_li(j),meta_ui(j),nlevel)) = rates(idx(meta_li(j),meta_ui(j),nlevel)) + common * meta_inv_gl(j) * boltz
          rates(idx(meta_ui(j),meta_li(j),nlevel)) = rates(idx(meta_ui(j),meta_li(j),nlevel)) + common * meta_inv_gu(j)
       end do
       status = solve_pop_from_flat_work(nlevel, rates, pop, a, b, x)
       if (status /= 0) then
          failures = failures + 1_c_int; cycle
       end if
       line_power = 0.0d0
       do j = 1, nline
          line_power = line_power + pop(line_idx(j)) * line_val(j)
       end do
       if (.not.(line_power > 0.0d0) .or. .not.ieee_is_finite_local(line_power)) then
          failures = failures + 1_c_int; cycle
       end if
       j_line = line_power / ne
       abundance = (lf / hb) * jhb / j_line
       if (.not.ieee_is_finite_local(abundance)) then
          failures = failures + 1_c_int; cycle
       end if
       out_line_emissivity_samples(i) = j_line
       out_abundance_samples(i) = abundance
    end do
    out_failures = failures
    deallocate(rates,pop,a,b,x,log_temperatures,meta_tr,meta_li,meta_ui,meta_first,meta_last,meta_inv_gl,meta_inv_gu,meta_de_over_k,line_idx,line_val)
    solve_abundance_mc = 0
  end function solve_abundance_mc

  integer(c_int) function solve_temperature_equib(nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, &
       temperatures, strengths, numerator_coeff, denominator_coeff, target_ratio, density, temp_min, temp_max, temp_guess, n_sample, n_iter, &
       out_temperature, out_ratio) bind(C, name="ct_f90_solve_temperature_equib")
    integer(c_int), value, intent(in) :: nlevel, n_trans, n_temp, n_sample, n_iter
    real(c_double), intent(in) :: radiative_rates(*), level_g(*), level_energy_cm(*), temperatures(*), strengths(*), numerator_coeff(*), denominator_coeff(*)
    integer(c_int), intent(in) :: level1(*), level2(*)
    real(c_double), value, intent(in) :: target_ratio, density, temp_min, temp_max, temp_guess
    real(c_double), intent(out) :: out_temperature, out_ratio
    integer :: n, ns, nit, it, m, k, nint, nnew, nroots, status
    real(c_double), allocatable :: ia(:), ib(:), na(:), nb(:), roots(:), xs(:), ys(:)
    real(c_double) :: loga, logb, frac, y, ay, best_x, best_abs, result, lg, dist, best_dist, ratio

    if (nlevel <= 0 .or. n_trans < 0 .or. n_temp <= 0 .or. .not.(target_ratio > 0.0d0) .or. .not.(density >= 0.0d0) .or. &
        .not.(temp_min > 0.0d0) .or. .not.(temp_max > temp_min)) then
       solve_temperature_equib = 1; return
    end if
    n = nlevel; ns = max(3, n_sample); nit = max(1, n_iter)
    allocate(ia(1024), ib(1024), na(1024), nb(1024), roots(4096), xs(ns), ys(ns))
    nint = 1; ia(1) = temp_min; ib(1) = temp_max; nroots = 0
    best_x = ieee_nan_local(); best_abs = huge(1.0d0)
    do it = 1, nit
       nnew = 0
       do m = 1, nint
          loga = log10(ia(m)); logb = log10(ib(m))
          do k = 1, ns
             frac = real(k - 1, c_double) / real(ns - 1, c_double)
             xs(k) = 10.0d0 ** (loga + frac * (logb - loga))
             ratio = eval_temperature_ratio(n, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, temperatures, strengths, &
                  numerator_coeff, denominator_coeff, xs(k), density, status)
             y = ratio - target_ratio; ys(k) = y
             if (status == 0 .and. ieee_is_finite_local(y)) then
                ay = abs(y)
                if (ay < best_abs) then
                   best_abs = ay; best_x = xs(k)
                end if
             end if
          end do
          do k = 1, ns - 1
             if (.not.(ieee_is_finite_local(ys(k)) .and. ieee_is_finite_local(ys(k+1)))) cycle
             if (ys(k) == 0.0d0) then
                nroots = nroots + 1; roots(nroots) = xs(k)
             else if (ys(k) * ys(k+1) <= 0.0d0) then
                nnew = nnew + 1
                if (nnew <= size(na)) then
                   na(nnew) = xs(k); nb(nnew) = xs(k+1)
                end if
             end if
          end do
       end do
       if (nnew == 0) exit
       nint = min(nnew, size(ia)); ia(1:nint) = na(1:nint); ib(1:nint) = nb(1:nint)
    end do
    do m = 1, nint
       nroots = nroots + 1
       if (nroots <= size(roots)) roots(nroots) = sqrt(ia(m) * ib(m))
    end do
    result = best_x
    if (nroots > 0) then
       result = roots(1)
       if (temp_guess > 0.0d0 .and. ieee_is_finite_local(temp_guess)) then
          lg = log10(temp_guess); best_dist = huge(1.0d0)
          do k = 1, nroots
             if (.not.(roots(k) > 0.0d0) .or. .not.ieee_is_finite_local(roots(k))) cycle
             dist = abs(log10(roots(k)) - lg)
             if (dist < best_dist) then
                best_dist = dist; result = roots(k)
             end if
          end do
       end if
    end if
    if (.not.(result > 0.0d0) .or. .not.ieee_is_finite_local(result)) then
       solve_temperature_equib = 5; deallocate(ia,ib,na,nb,roots,xs,ys); return
    end if
    ratio = eval_temperature_ratio(n, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, temperatures, strengths, &
         numerator_coeff, denominator_coeff, result, density, status)
    if (status /= 0 .or. .not.ieee_is_finite_local(ratio)) then
       solve_temperature_equib = 6
    else
       out_temperature = result; out_ratio = ratio; solve_temperature_equib = 0
    end if
    deallocate(ia,ib,na,nb,roots,xs,ys)
  end function solve_temperature_equib


  integer(c_int) function solve_temperature_mc(nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, &
       temperatures, strengths, numerator_coeff, denominator_coeff, target_ratios, densities, nsample, temp_min, temp_max, temp_guess, &
       n_sample, n_iter, out_temperatures, out_ratios) bind(C, name="ct_f90_solve_temperature_mc")
    integer(c_int), value, intent(in) :: nlevel, n_trans, n_temp, nsample, n_sample, n_iter
    real(c_double), intent(in) :: radiative_rates(*), level_g(*), level_energy_cm(*), temperatures(*), strengths(*), numerator_coeff(*), denominator_coeff(*)
    integer(c_int), intent(in) :: level1(*), level2(*)
    real(c_double), intent(in) :: target_ratios(*), densities(*)
    real(c_double), value, intent(in) :: temp_min, temp_max, temp_guess
    real(c_double), intent(out) :: out_temperatures(*), out_ratios(*)
    integer :: i, status, failures
    real(c_double) :: tv, rv
    if (nlevel <= 0 .or. n_trans < 0 .or. n_temp <= 0 .or. nsample < 0 .or. .not.(temp_min > 0.0d0) .or. .not.(temp_max > temp_min)) then
       solve_temperature_mc = -1; return
    end if
    failures = 0
    do i = 1, nsample
       tv = ieee_nan_local(); rv = ieee_nan_local(); status = 1
       if (target_ratios(i) > 0.0d0 .and. densities(i) >= 0.0d0 .and. ieee_is_finite_local(target_ratios(i)) .and. ieee_is_finite_local(densities(i))) then
          status = solve_temperature_equib(nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, &
               temperatures, strengths, numerator_coeff, denominator_coeff, target_ratios(i), densities(i), temp_min, temp_max, temp_guess, &
               n_sample, n_iter, tv, rv)
       end if
       if (status /= 0) then
          failures = failures + 1
          tv = ieee_nan_local(); rv = ieee_nan_local()
       end if
       out_temperatures(i) = tv; out_ratios(i) = rv
    end do
    solve_temperature_mc = failures
  end function solve_temperature_mc

  integer(c_int) function solve_density_one_grid(nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, &
       temperatures, strengths, numerator_coeff, denominator_coeff, target_ratio, temperature, density_min, density_max, density_guess, &
       n_sample, n_iter, out_density, out_ratio)
    integer(c_int), value, intent(in) :: nlevel, n_trans, n_temp, n_sample, n_iter
    real(c_double), intent(in) :: radiative_rates(*), level_g(*), level_energy_cm(*), temperatures(*), strengths(*), numerator_coeff(*), denominator_coeff(*)
    integer(c_int), intent(in) :: level1(*), level2(*)
    real(c_double), value, intent(in) :: target_ratio, temperature, density_min, density_max, density_guess
    real(c_double), intent(out) :: out_density, out_ratio
    integer :: ns, nit, it, m, k, nint, nnew, nroots, status
    real(c_double), allocatable :: ia(:), ib(:), na(:), nb(:), roots(:), xs(:), ys(:)
    real(c_double) :: loga, logb, frac, y, ay, best_x, best_abs, result, lg, dist, best_dist, ratio
    if (nlevel <= 0 .or. n_trans < 0 .or. n_temp <= 0 .or. .not.(target_ratio > 0.0d0) .or. .not.(temperature > 0.0d0) .or. &
        .not.(density_min > 0.0d0) .or. .not.(density_max > density_min)) then
       solve_density_one_grid = 1; return
    end if
    ns = max(3, n_sample); nit = max(1, n_iter)
    allocate(ia(1024), ib(1024), na(1024), nb(1024), roots(4096), xs(ns), ys(ns))
    nint = 1; ia(1) = density_min; ib(1) = density_max; nroots = 0
    best_x = ieee_nan_local(); best_abs = huge(1.0d0)
    do it = 1, nit
       nnew = 0
       do m = 1, nint
          loga = log10(ia(m)); logb = log10(ib(m))
          do k = 1, ns
             frac = real(k - 1, c_double) / real(ns - 1, c_double)
             xs(k) = 10.0d0 ** (loga + frac * (logb - loga))
             ratio = eval_temperature_ratio(nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, temperatures, strengths, &
                  numerator_coeff, denominator_coeff, temperature, xs(k), status)
             y = ratio - target_ratio; ys(k) = y
             if (status == 0 .and. ieee_is_finite_local(y)) then
                ay = abs(y)
                if (ay < best_abs) then
                   best_abs = ay; best_x = xs(k)
                end if
             end if
          end do
          do k = 1, ns - 1
             if (.not.(ieee_is_finite_local(ys(k)) .and. ieee_is_finite_local(ys(k+1)))) cycle
             if (ys(k) == 0.0d0) then
                nroots = nroots + 1; roots(nroots) = xs(k)
             else if (ys(k) * ys(k+1) <= 0.0d0) then
                nnew = nnew + 1
                if (nnew <= size(na)) then
                   na(nnew) = xs(k); nb(nnew) = xs(k+1)
                end if
             end if
          end do
       end do
       if (nnew == 0) exit
       nint = min(nnew, size(ia)); ia(1:nint) = na(1:nint); ib(1:nint) = nb(1:nint)
    end do
    do m = 1, nint
       nroots = nroots + 1
       if (nroots <= size(roots)) roots(nroots) = sqrt(ia(m) * ib(m))
    end do
    result = best_x
    if (nroots > 0) then
       result = roots(1)
       if (density_guess > 0.0d0 .and. ieee_is_finite_local(density_guess)) then
          lg = log10(density_guess); best_dist = huge(1.0d0)
          do k = 1, nroots
             if (.not.(roots(k) > 0.0d0) .or. .not.ieee_is_finite_local(roots(k))) cycle
             dist = abs(log10(roots(k)) - lg)
             if (dist < best_dist) then
                best_dist = dist; result = roots(k)
             end if
          end do
       end if
    end if
    if (.not.(result > 0.0d0) .or. .not.ieee_is_finite_local(result)) then
       solve_density_one_grid = 5; deallocate(ia,ib,na,nb,roots,xs,ys); return
    end if
    ratio = eval_temperature_ratio(nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, temperatures, strengths, &
         numerator_coeff, denominator_coeff, temperature, result, status)
    if (status /= 0 .or. .not.ieee_is_finite_local(ratio)) then
       solve_density_one_grid = 6
    else
       out_density = result; out_ratio = ratio; solve_density_one_grid = 0
    end if
    deallocate(ia,ib,na,nb,roots,xs,ys)
  end function solve_density_one_grid

  integer(c_int) function solve_density_mc(nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, &
       temperatures, strengths, numerator_coeff, denominator_coeff, target_ratios, sample_temperatures, nsample, density_min, density_max, density_guess, &
       n_sample, n_iter, out_densities, out_ratios) bind(C, name="ct_f90_solve_density_mc")
    integer(c_int), value, intent(in) :: nlevel, n_trans, n_temp, nsample, n_sample, n_iter
    real(c_double), intent(in) :: radiative_rates(*), level_g(*), level_energy_cm(*), temperatures(*), strengths(*), numerator_coeff(*), denominator_coeff(*)
    integer(c_int), intent(in) :: level1(*), level2(*)
    real(c_double), intent(in) :: target_ratios(*), sample_temperatures(*)
    real(c_double), value, intent(in) :: density_min, density_max, density_guess
    real(c_double), intent(out) :: out_densities(*), out_ratios(*)
    integer :: i, status, failures
    real(c_double) :: dv, rv
    if (nlevel <= 0 .or. n_trans < 0 .or. n_temp <= 0 .or. nsample < 0 .or. .not.(density_min > 0.0d0) .or. .not.(density_max > density_min)) then
       solve_density_mc = -1; return
    end if
    failures = 0
    do i = 1, nsample
       dv = ieee_nan_local(); rv = ieee_nan_local(); status = 1
       if (target_ratios(i) > 0.0d0 .and. sample_temperatures(i) > 0.0d0 .and. ieee_is_finite_local(target_ratios(i)) .and. ieee_is_finite_local(sample_temperatures(i))) then
          status = solve_density_one_grid(nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2, &
               temperatures, strengths, numerator_coeff, denominator_coeff, target_ratios(i), sample_temperatures(i), density_min, density_max, density_guess, &
               n_sample, n_iter, dv, rv)
       end if
       if (status /= 0) then
          failures = failures + 1
          dv = ieee_nan_local(); rv = ieee_nan_local()
       end if
       out_densities(i) = dv; out_ratios(i) = rv
    end do
    solve_density_mc = failures
  end function solve_density_mc



  integer(c_int) function solve_cross_temden_mc(temp_nlevel, temp_n_trans, temp_n_temp, temp_radiative_rates, temp_level_g, temp_level_energy_cm, &
       temp_level1, temp_level2, temp_temperatures, temp_strengths, temp_numerator_coeff, temp_denominator_coeff, &
       dens_nlevel, dens_n_trans, dens_n_temp, dens_radiative_rates, dens_level_g, dens_level_energy_cm, &
       dens_level1, dens_level2, dens_temperatures, dens_strengths, dens_numerator_coeff, dens_denominator_coeff, &
       temp_target_ratios, dens_target_ratios, nsample, temp_min, temp_max, temp_guess, dens_min, dens_max, dens_guess, &
       max_cross_iter, tol, n_sample, n_iter, out_temperatures, out_densities, out_temp_ratios, out_dens_ratios) &
       bind(C, name="ct_f90_solve_cross_temden_mc")
    integer(c_int), value, intent(in) :: temp_nlevel, temp_n_trans, temp_n_temp, dens_nlevel, dens_n_trans, dens_n_temp
    integer(c_int), value, intent(in) :: nsample, max_cross_iter, n_sample, n_iter
    real(c_double), intent(in) :: temp_radiative_rates(*), temp_level_g(*), temp_level_energy_cm(*), temp_temperatures(*), temp_strengths(*)
    real(c_double), intent(in) :: temp_numerator_coeff(*), temp_denominator_coeff(*)
    real(c_double), intent(in) :: dens_radiative_rates(*), dens_level_g(*), dens_level_energy_cm(*), dens_temperatures(*), dens_strengths(*)
    real(c_double), intent(in) :: dens_numerator_coeff(*), dens_denominator_coeff(*)
    integer(c_int), intent(in) :: temp_level1(*), temp_level2(*), dens_level1(*), dens_level2(*)
    real(c_double), intent(in) :: temp_target_ratios(*), dens_target_ratios(*)
    real(c_double), value, intent(in) :: temp_min, temp_max, temp_guess, dens_min, dens_max, dens_guess, tol
    real(c_double), intent(out) :: out_temperatures(*), out_densities(*), out_temp_ratios(*), out_dens_ratios(*)
    integer :: i, it, status, failures, maxit
    real(c_double) :: T, ne, newT, newNe, tratio, dratio, dT, dNe, reltol

    if (temp_nlevel <= 0 .or. dens_nlevel <= 0 .or. temp_n_trans < 0 .or. dens_n_trans < 0 .or. temp_n_temp <= 0 .or. dens_n_temp <= 0 .or. &
        nsample < 0 .or. .not.(temp_min > 0.0d0) .or. .not.(temp_max > temp_min) .or. .not.(dens_min > 0.0d0) .or. .not.(dens_max > dens_min)) then
       solve_cross_temden_mc = -1; return
    end if
    failures = 0
    maxit = max(1, max_cross_iter)
    reltol = tol
    if (.not.(reltol > 0.0d0) .or. .not.ieee_is_finite_local(reltol)) reltol = 1.0d-3
    do i = 1, nsample
       T = temp_guess
       if (.not.(T > 0.0d0) .or. .not.ieee_is_finite_local(T)) T = 10000.0d0
       ne = dens_guess
       if (.not.(ne > 0.0d0) .or. .not.ieee_is_finite_local(ne)) ne = 1000.0d0
       tratio = ieee_nan_local(); dratio = ieee_nan_local(); status = 0
       if (.not.(temp_target_ratios(i) > 0.0d0) .or. .not.(dens_target_ratios(i) > 0.0d0) .or. &
           .not.ieee_is_finite_local(temp_target_ratios(i)) .or. .not.ieee_is_finite_local(dens_target_ratios(i))) status = 1
       do it = 1, maxit
          if (status /= 0) exit
          status = solve_temperature_equib(temp_nlevel, temp_n_trans, temp_n_temp, temp_radiative_rates, temp_level_g, temp_level_energy_cm, &
               temp_level1, temp_level2, temp_temperatures, temp_strengths, temp_numerator_coeff, temp_denominator_coeff, &
               temp_target_ratios(i), ne, temp_min, temp_max, T, n_sample, n_iter, newT, tratio)
          if (status /= 0 .or. .not.(newT > 0.0d0) .or. .not.ieee_is_finite_local(newT)) exit
          status = solve_density_one_grid(dens_nlevel, dens_n_trans, dens_n_temp, dens_radiative_rates, dens_level_g, dens_level_energy_cm, &
               dens_level1, dens_level2, dens_temperatures, dens_strengths, dens_numerator_coeff, dens_denominator_coeff, &
               dens_target_ratios(i), newT, dens_min, dens_max, ne, n_sample, n_iter, newNe, dratio)
          if (status /= 0 .or. .not.(newNe > 0.0d0) .or. .not.ieee_is_finite_local(newNe)) exit
          dT = abs(newT - T) / max(abs(T), 1.0d0)
          dNe = abs(newNe - ne) / max(abs(ne), 1.0d0)
          T = newT; ne = newNe
          if (max(dT, dNe) <= reltol) exit
       end do
       if (status /= 0 .or. .not.(T > 0.0d0) .or. .not.(ne > 0.0d0) .or. .not.ieee_is_finite_local(T) .or. .not.ieee_is_finite_local(ne)) then
          failures = failures + 1
          T = ieee_nan_local(); ne = ieee_nan_local(); tratio = ieee_nan_local(); dratio = ieee_nan_local()
       end if
       out_temperatures(i) = T; out_densities(i) = ne; out_temp_ratios(i) = tratio; out_dens_ratios(i) = dratio
    end do
    solve_cross_temden_mc = failures
  end function solve_cross_temden_mc

end module ct_populations_f90_mod

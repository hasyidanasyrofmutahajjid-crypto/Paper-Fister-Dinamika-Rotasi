"""Simulasi, Pengolahan Data, Verifikasi, dan Analisis Ketidakpastian
Studi Kasus: Pendulum Fisis Batang (Dinamika Rotasi).

Kompatibel dengan Python standar (>= 3.10) tanpa dependensi eksternal.
Keluaran berupa file .dat (untuk Gnuplot) dan ringkasan numerik di folder output/.
"""

from __future__ import annotations

import csv
import json
import math
import random
import statistics
from pathlib import Path
from typing import Dict, List, Tuple


ROOT_DIR = Path(__file__).resolve().parent.parent
CONFIG_PATH = ROOT_DIR / "config_kasus.json"
OUTPUT_DIR = ROOT_DIR / "output"


def load_config(path: Path = CONFIG_PATH) -> dict:
    """Membaca parameter kasus dari berkas JSON."""
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)


def momen_inersia_batang_cm(massa: float, panjang: float) -> float:
    """Momen inersia batang homogen terhadap pusat massa: I_cm = (1/12) M L^2."""
    return (1.0 / 12.0) * massa * panjang**2


def periode_teori_linear(k_sq: float, d: float, g: float) -> float:
    """Periode pendulum fisis aproksimasi sudut kecil: T = 2*pi*sqrt((k^2+d^2)/(g*d))."""
    return 2.0 * math.pi * math.sqrt((k_sq + d**2) / (g * d))


def periode_koreksi_orde2(t0: float, theta0_rad: float) -> float:
    """Koreksi periode amplitudo hingga orde ke-4: T = T0*(1 + theta0^2/16 + 11*theta0^4/3072)."""
    return t0 * (1.0 + (theta0_rad**2) / 16.0 + (11.0 * theta0_rad**4) / 3072.0)


def simulasi_rk4(
    k_sq: float,
    d: float,
    g: float,
    theta0_rad: float,
    dt: float,
    t_max: float,
    zeta: float = 0.0,
    nonlinear: bool = True,
) -> Tuple[List[float], List[float], List[float], List[float]]:
    """Menyelesaikan persamaan gerak pendulum fisis dengan metode Runge-Kutta orde 4 (RK4).

    Persamaan: theta'' + 2*zeta*omega0*theta' + omega0^2 * f(theta) = 0
    dengan omega0^2 = g*d / (k^2 + d^2), f(theta) = sin(theta) jika nonlinear.
    Mengembalikan (t_list, theta_list, omega_list, energi_list).
    """
    omega0_sq = (g * d) / (k_sq + d**2)
    omega0 = math.sqrt(omega0_sq)
    c_damp = 2.0 * zeta * omega0

    def deriv(theta: float, omega: float) -> Tuple[float, float]:
        restoring = math.sin(theta) if nonlinear else theta
        alpha = -c_damp * omega - omega0_sq * restoring
        return omega, alpha

    n_steps = int(round(t_max / dt))
    t = 0.0
    theta = theta0_rad
    omega = 0.0

    # Energi ternormalisasi oleh (I_poros): E/I = 0.5*omega^2 + omega0^2*(1 - cos(theta))
    def energi_norm(th: float, om: float) -> float:
        pot = (1.0 - math.cos(th)) if nonlinear else 0.5 * th**2
        return 0.5 * om**2 + omega0_sq * pot

    t_list = [t]
    theta_list = [theta]
    omega_list = [omega]
    energi_list = [energi_norm(theta, omega)]

    for _ in range(n_steps):
        k1_th, k1_om = deriv(theta, omega)
        k2_th, k2_om = deriv(theta + 0.5 * dt * k1_th, omega + 0.5 * dt * k1_om)
        k3_th, k3_om = deriv(theta + 0.5 * dt * k2_th, omega + 0.5 * dt * k2_om)
        k4_th, k4_om = deriv(theta + dt * k3_th, omega + dt * k3_om)

        theta += (dt / 6.0) * (k1_th + 2.0 * k2_th + 2.0 * k3_th + k4_th)
        omega += (dt / 6.0) * (k1_om + 2.0 * k2_om + 2.0 * k3_om + k4_om)
        t += dt

        t_list.append(t)
        theta_list.append(theta)
        omega_list.append(omega)
        energi_list.append(energi_norm(theta, omega))

    return t_list, theta_list, omega_list, energi_list


def ekstrak_periode_rk4(
    k_sq: float,
    d: float,
    g: float,
    theta0_rad: float,
    dt: float,
    zeta: float = 0.0,
) -> float:
    """Mengukur periode pertama T dari simulasi RK4 dengan interpolasi lintasan nol."""
    t0_est = periode_teori_linear(k_sq, d, g)
    t_max = max(2.2 * t0_est, 4.0)
    t_list, theta_list, _, _ = simulasi_rk4(
        k_sq, d, g, theta0_rad, dt, t_max, zeta=zeta, nonlinear=True
    )

    crossings_neg_to_pos: List[float] = []
    crossings_pos_to_neg: List[float] = []

    for i in range(1, len(theta_list)):
        th_prev, th_curr = theta_list[i - 1], theta_list[i]
        t_prev, t_curr = t_list[i - 1], t_list[i]
        if th_prev >= 0.0 and th_curr < 0.0:
            frac = th_prev / (th_prev - th_curr)
            crossings_pos_to_neg.append(t_prev + frac * (t_curr - t_prev))
        elif th_prev <= 0.0 and th_curr > 0.0:
            frac = -th_prev / (th_curr - th_prev)
            crossings_neg_to_pos.append(t_prev + frac * (t_curr - t_prev))

    if len(crossings_pos_to_neg) >= 2:
        return crossings_pos_to_neg[1] - crossings_pos_to_neg[0]
    if len(crossings_neg_to_pos) >= 2:
        return crossings_neg_to_pos[1] - crossings_neg_to_pos[0]
    raise RuntimeError("Simulasi terlalu singkat untuk mendeteksi satu periode penuh.")


def regresi_linier_kovarians(
    x: List[float], y: List[float]
) -> Dict[str, float]:
    """Regresi linier kuadrat terkecil y = m*x + c beserta matriks kovarians parameter."""
    n = len(x)
    if n < 3 or n != len(y):
        raise ValueError("Regresi membutuhkan minimal 3 pasang titik data yang sama panjang.")

    x_bar = sum(x) / n
    y_bar = sum(y) / n
    s_xx = sum((xi - x_bar) ** 2 for xi in x)
    s_xy = sum((xi - x_bar) * (yi - y_bar) for xi, yi in zip(x, y))
    s_yy = sum((yi - y_bar) ** 2 for yi in y)

    m = s_xy / s_xx
    c = y_bar - m * x_bar

    rss = sum((yi - (m * xi + c)) ** 2 for xi, yi in zip(x, y))
    s_sq = rss / (n - 2)

    var_m = s_sq / s_xx
    var_c = s_sq * (1.0 / n + (x_bar**2) / s_xx)
    cov_mc = -x_bar * s_sq / s_xx
    r_sq = 1.0 - (rss / s_yy) if s_yy > 0 else 1.0

    return {
        "m": m,
        "c": c,
        "u_m": math.sqrt(var_m),
        "u_c": math.sqrt(var_c),
        "cov_mc": cov_mc,
        "r_sq": r_sq,
        "s_res": math.sqrt(s_sq),
    }


def buat_csv_uji_sintetik(cfg: dict, target_csv: Path) -> None:
    """Membuat data uji sintetik berlabel jelas untuk memverifikasi pipeline analisis."""
    rng = random.Random(cfg["data_eksperimen"]["seed_sintetik"])
    m_rod = cfg["batang"]["massa_M_kg"]
    l_rod = cfg["batang"]["panjang_L_m"]
    g_ref = cfg["lingkungan"]["g_ref_m_s2"]
    dt = cfg["simulasi"]["dt_s"]
    theta0_rad = math.radians(cfg["simulasi"]["theta0_kecil_deg"])
    zeta = cfg["simulasi"]["koef_redaman_rasio_zeta"]
    k_sq = momen_inersia_batang_cm(m_rod, l_rod) / m_rod

    target_csv.parent.mkdir(parents=True, exist_ok=True)
    with target_csv.open("w", newline="", encoding="utf-8") as f:
        f.write("# PERINGATAN: DATA UJI SINTETIK (SIMULASI + NOISE) UNTUK VALIDASI PIPELINE.\n")
        f.write("# Ganti dengan data CSV nyata dari Arduino pada data/pengukuran_eksperimen.csv\n")
        writer = csv.writer(f)
        writer.writerow(["d_m", "ayunan_ke", "periode_s", "dt_blok_us"])

        for d in cfg["simulasi"]["daftar_d_m"]:
            t_dasar = ekstrak_periode_rk4(k_sq, d, g_ref, theta0_rad, dt, zeta=zeta)
            # Simulasi jitter pewaktuan ~0.8 ms + ketidakpastian posisi lubang ~0.5 mm
            d_aktual = d + rng.gauss(0.0, 0.0003)
            t_aktual = ekstrak_periode_rk4(k_sq, d_aktual, g_ref, theta0_rad, dt, zeta=zeta)
            for idx in range(1, 11):
                t_ukur = t_aktual + rng.gauss(0.0, 0.0008)
                writer.writerow([f"{d:.4f}", idx, f"{t_ukur:.6f}", 4200])


def muat_data_eksperimen(cfg: dict) -> Tuple[Path, bool, Dict[float, List[float]]]:
    """Memuat data CSV nyata jika ada; jika belum ada, membuat dan memakai CSV uji sintetik."""
    real_path = ROOT_DIR / cfg["data_eksperimen"]["file_csv_nyata"]
    if real_path.exists():
        csv_path = real_path
        is_synthetic = False
    else:
        csv_path = ROOT_DIR / cfg["data_eksperimen"]["file_csv_uji_sintetik"]
        buat_csv_uji_sintetik(cfg, csv_path)
        is_synthetic = True

    kelompok: Dict[float, List[float]] = {}
    with csv_path.open("r", encoding="utf-8") as f:
        lines = [line for line in f if line.strip() and not line.lstrip().startswith("#")]
    reader = csv.DictReader(lines)
    for row in reader:
        d_val = round(float(row["d_m"]), 6)
        t_val = float(row["periode_s"])
        kelompok.setdefault(d_val, []).append(t_val)

    return csv_path, is_synthetic, dict(sorted(kelompok.items()))


def jalankan_verifikasi(cfg: dict) -> dict:
    """Menjalankan 3 uji verifikasi internal: konservasi energi, konvergensi dt, dan titik konjugat."""
    m_rod = cfg["batang"]["massa_M_kg"]
    l_rod = cfg["batang"]["panjang_L_m"]
    g_ref = cfg["lingkungan"]["g_ref_m_s2"]
    k_sq = momen_inersia_batang_cm(m_rod, l_rod) / m_rod
    d_uji = cfg["simulasi"]["d_uji_deret_waktu_m"]

    # 1. Uji konservasi energi (tanpa redaman, sudut besar 30 deg)
    _, _, _, e_list = simulasi_rk4(
        k_sq, d_uji, g_ref, math.radians(30.0), dt=0.001, t_max=10.0, zeta=0.0, nonlinear=True
    )
    e0 = e_list[0]
    drift_energi_maks = max(abs(e - e0) / e0 for e in e_list)

    # 2. Uji konvergensi langkah waktu dt pada sudut 45 deg
    dt_candidates = [0.02, 0.01, 0.005, 0.002, 0.001, 0.0005]
    t_ref_halus = ekstrak_periode_rk4(k_sq, d_uji, g_ref, math.radians(45.0), dt=0.0002, zeta=0.0)
    konvergensi_rows = []
    for dt_c in dt_candidates:
        t_val = ekstrak_periode_rk4(k_sq, d_uji, g_ref, math.radians(45.0), dt=dt_c, zeta=0.0)
        _, _, _, e_c = simulasi_rk4(
            k_sq, d_uji, g_ref, math.radians(45.0), dt=dt_c, t_max=5.0, zeta=0.0, nonlinear=True
        )
        drift_c = max(abs(e - e_c[0]) / e_c[0] for e in e_c)
        galat_rel = abs(t_val - t_ref_halus) / t_ref_halus
        konvergensi_rows.append((dt_c, t_val, galat_rel, drift_c))

    # 3. Uji titik konjugat d1 * d2 = k^2 (0.15 m dan 0.20 m untuk L = 0.60 m -> k^2 = 0.0300 m^2)
    d1 = 0.15
    d2 = k_sq / d1
    t_d1 = periode_teori_linear(k_sq, d1, g_ref)
    t_d2 = periode_teori_linear(k_sq, d2, g_ref)

    # 4. Uji konsistensi Teorema Steiner komposit
    m_b = 0.100
    x_b = cfg["simulasi"]["posisi_massa_tambahan_dari_cm_m"]
    s_cm = (m_b * x_b) / (m_rod + m_b)
    i_cm_tot = (momen_inersia_batang_cm(m_rod, l_rod) + m_rod * s_cm**2) + m_b * (x_b - s_cm) ** 2
    d_eff = d_uji + s_cm
    i_poros_via_cm = i_cm_tot + (m_rod + m_b) * d_eff**2
    i_poros_langsung = (momen_inersia_batang_cm(m_rod, l_rod) + m_rod * d_uji**2) + m_b * (d_uji + x_b) ** 2
    selisih_steiner = abs(i_poros_via_cm - i_poros_langsung)

    return {
        "drift_energi_maks": drift_energi_maks,
        "konvergensi_rows": konvergensi_rows,
        "t_ref_halus": t_ref_halus,
        "d1": d1,
        "d2": d2,
        "t_d1": t_d1,
        "t_d2": t_d2,
        "selisih_T_konjugat": abs(t_d1 - t_d2),
        "selisih_steiner": selisih_steiner,
    }


def main() -> None:
    """Titik masuk utama: jalankan simulasi, pengolahan data, verifikasi, dan ekspor .dat."""
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    cfg = load_config()

    m_rod = cfg["batang"]["massa_M_kg"]
    u_m = cfg["batang"]["u_M_kg"]
    l_rod = cfg["batang"]["panjang_L_m"]
    u_l = cfg["batang"]["u_L_m"]
    u_d = cfg["batang"]["u_d_m"]
    g_ref = cfg["lingkungan"]["g_ref_m_s2"]
    dt = cfg["simulasi"]["dt_s"]
    theta0_kecil = math.radians(cfg["simulasi"]["theta0_kecil_deg"])
    zeta = cfg["simulasi"]["koef_redaman_rasio_zeta"]
    u_t_res = cfg["sensor"]["resolusi_waktu_s"] / math.sqrt(12.0)

    # Nilai teoretis / geometris batang homogen
    i_geom = momen_inersia_batang_cm(m_rod, l_rod)
    u_i_geom = i_geom * math.sqrt((u_m / m_rod) ** 2 + 4.0 * (u_l / l_rod) ** 2)
    k_sq_teori = i_geom / m_rod
    k_teori = math.sqrt(k_sq_teori)

    # Muat data eksperimen (nyata atau uji sintetik)
    csv_path, is_synthetic, data_kelompok = muat_data_eksperimen(cfg)

    # Hitung rata-rata T(d) dan ketidakpastian gabungan Tipe A + Tipe B
    d_list: List[float] = []
    t_mean_list: List[float] = []
    u_t_list: List[float] = []
    x_reg: List[float] = []
    y_reg: List[float] = []
    u_y_reg: List[float] = []

    for d, t_samples in data_kelompok.items():
        n_rep = len(t_samples)
        t_mean = statistics.mean(t_samples)
        u_t_a = statistics.stdev(t_samples) / math.sqrt(n_rep) if n_rep > 1 else 0.0
        u_t = math.sqrt(u_t_a**2 + u_t_res**2)

        d_list.append(d)
        t_mean_list.append(t_mean)
        u_t_list.append(u_t)

        x_val = d**2
        y_val = (t_mean**2) * d
        # Propagasi GUM: u(T^2 * d) = sqrt((2*T*d*u_T)^2 + (T^2*u_d)^2)
        u_y = math.sqrt((2.0 * t_mean * d * u_t) ** 2 + (t_mean**2 * u_d) ** 2)

        x_reg.append(x_val)
        y_reg.append(y_val)
        u_y_reg.append(u_y)

    # Regresi linearisasi K-5: T^2 d = m * d^2 + c
    reg = regresi_linier_kovarians(x_reg, y_reg)
    m_slope, c_int = reg["m"], reg["c"]
    u_m_slope, u_c_int, cov_mc = reg["u_m"], reg["u_c"], reg["cov_mc"]

    g_reg = (4.0 * math.pi**2) / m_slope
    u_g_reg = ((4.0 * math.pi**2) / (m_slope**2)) * u_m_slope

    k_sq_reg = c_int / m_slope
    dk2_dc = 1.0 / m_slope
    dk2_dm = -c_int / (m_slope**2)
    var_k2 = (
        (dk2_dc**2) * (u_c_int**2)
        + (dk2_dm**2) * (u_m_slope**2)
        + 2.0 * dk2_dc * dk2_dm * cov_mc
    )
    u_k_sq_reg = math.sqrt(max(var_k2, 0.0))

    i_reg = m_rod * k_sq_reg
    u_i_reg = i_reg * math.sqrt((u_m / m_rod) ** 2 + (u_k_sq_reg / k_sq_reg) ** 2)

    # Uji verifikasi internal
    verif = jalankan_verifikasi(cfg)

    # 1. Ekspor kurva T vs d (halus teori/RK4 + titik data)
    with (OUTPUT_DIR / "kurva_T_vs_d_halus.dat").open("w", encoding="utf-8") as f:
        f.write("# d_m  T_teori_linear_s  T_rk4_sudut_kecil_s  T_pendulum_sederhana_s\n")
        d_grid = [0.04 + 0.005 * i for i in range(57)]  # 0.04 m s.d. 0.32 m
        for dg in d_grid:
            t_lin = periode_teori_linear(k_sq_teori, dg, g_ref)
            t_rk = ekstrak_periode_rk4(k_sq_teori, dg, g_ref, theta0_kecil, dt, zeta=zeta)
            t_simp = 2.0 * math.pi * math.sqrt(dg / g_ref)
            f.write(f"{dg:.4f}  {t_lin:.6f}  {t_rk:.6f}  {t_simp:.6f}\n")

    with (OUTPUT_DIR / "kurva_T_vs_d_data.dat").open("w", encoding="utf-8") as f:
        f.write("# d_m  T_data_s  u_T_s  T_teori_s  selisih_persen\n")
        for d, tm, ut in zip(d_list, t_mean_list, u_t_list):
            t_th = periode_teori_linear(k_sq_teori, d, g_ref)
            pct = 100.0 * (tm - t_th) / t_th
            f.write(f"{d:.4f}  {tm:.6f}  {ut:.6f}  {t_th:.6f}  {pct:+.4f}\n")

    # 2. Ekspor data linearisasi T^2 d vs d^2
    with (OUTPUT_DIR / "linearisasi_T2d_vs_d2.dat").open("w", encoding="utf-8") as f:
        f.write("# d2_m2  T2d_s2m  u_T2d_s2m  T2d_fit_s2m\n")
        for xv, yv, uyv in zip(x_reg, y_reg, u_y_reg):
            y_fit = m_slope * xv + c_int
            f.write(f"{xv:.6f}  {yv:.6f}  {uyv:.6f}  {y_fit:.6f}\n")

    # 3. Ekspor validasi sudut besar theta_0
    d_ang = cfg["simulasi"]["d_uji_deret_waktu_m"]
    t0_ang = periode_teori_linear(k_sq_teori, d_ang, g_ref)
    with (OUTPUT_DIR / "validasi_sudut_besar.dat").open("w", encoding="utf-8") as f:
        f.write("# theta0_deg  T_linear_s  T_orde2_s  T_rk4_s  galat_linear_rk4_persen  galat_orde2_rk4_persen\n")
        for th_deg in cfg["simulasi"]["daftar_theta0_deg"]:
            th_rad = math.radians(th_deg)
            t_o2 = periode_koreksi_orde2(t0_ang, th_rad)
            t_rk = ekstrak_periode_rk4(k_sq_teori, d_ang, g_ref, th_rad, dt, zeta=0.0)
            err_lin = 100.0 * (t_rk - t0_ang) / t_rk
            err_o2 = 100.0 * (t_rk - t_o2) / t_rk
            f.write(f"{th_deg:.1f}  {t0_ang:.6f}  {t_o2:.6f}  {t_rk:.6f}  {err_lin:+.4f}  {err_o2:+.4f}\n")

    # 4. Ekspor variasi massa tambahan m_b (Teorema Steiner)
    x_b = cfg["simulasi"]["posisi_massa_tambahan_dari_cm_m"]
    d_grid_steiner = [0.06 + 0.005 * i for i in range(51)]  # 0.06 m s.d. 0.31 m
    m_b_list = cfg["simulasi"]["daftar_massa_tambahan_kg"]
    with (OUTPUT_DIR / "variasi_beban_steiner.dat").open("w", encoding="utf-8") as f:
        header_cols = "  ".join(f"T_mb_{int(round(mb*1000))}g_s" for mb in m_b_list)
        f.write(f"# d0_m  {header_cols}\n")
        for d0 in d_grid_steiner:
            vals = []
            for mb in m_b_list:
                m_tot = m_rod + mb
                s_cm = (mb * x_b) / m_tot
                d_eff = d0 + s_cm
                i_cm_tot = (i_geom + m_rod * s_cm**2) + mb * (x_b - s_cm) ** 2
                k_sq_comp = i_cm_tot / m_tot
                vals.append(f"{periode_teori_linear(k_sq_comp, d_eff, g_ref):.6f}")
            f.write(f"{d0:.4f}  " + "  ".join(vals) + "\n")

    # 5. Ekspor deret waktu theta(t) pada sudut 45 deg
    th_ts_rad = math.radians(cfg["simulasi"]["theta0_uji_deret_waktu_deg"])
    t_max_ts = cfg["simulasi"]["durasi_deret_waktu_s"]
    t_lin_s, th_lin_s, _, _ = simulasi_rk4(
        k_sq_teori, d_ang, g_ref, th_ts_rad, dt, t_max_ts, zeta=0.0, nonlinear=False
    )
    _, th_nl_s, _, _ = simulasi_rk4(
        k_sq_teori, d_ang, g_ref, th_ts_rad, dt, t_max_ts, zeta=0.0, nonlinear=True
    )
    _, th_damp_s, _, _ = simulasi_rk4(
        k_sq_teori, d_ang, g_ref, th_ts_rad, dt, t_max_ts, zeta=zeta, nonlinear=True
    )
    with (OUTPUT_DIR / "deret_waktu_theta.dat").open("w", encoding="utf-8") as f:
        f.write("# t_s  theta_linear_deg  theta_nonlinear_deg  theta_teredam_deg\n")
        stride = 5  # setiap 5 ms agar file ringkas dan halus untuk Gnuplot
        for idx in range(0, len(t_lin_s), stride):
            f.write(
                f"{t_lin_s[idx]:.4f}  "
                f"{math.degrees(th_lin_s[idx]):.4f}  "
                f"{math.degrees(th_nl_s[idx]):.4f}  "
                f"{math.degrees(th_damp_s[idx]):.4f}\n"
            )

    # 6. Ekspor konvergensi RK4
    with (OUTPUT_DIR / "konvergensi_rk4.dat").open("w", encoding="utf-8") as f:
        f.write("# dt_s  T_s  galat_rel_T  drift_energi_maks\n")
        for dt_c, t_v, g_rel, dr_e in verif["konvergensi_rows"]:
            f.write(f"{dt_c:.5f}  {t_v:.7f}  {g_rel:.3e}  {dr_e:.3e}\n")

    # Ringkasan konsol dan file teks
    simpangan_g = 100.0 * (g_reg - g_ref) / g_ref
    simpangan_i = 100.0 * (i_reg - i_geom) / i_geom
    label_sumber = "DATA UJI SINTETIK (ganti dengan data Arduino nyata)" if is_synthetic else "DATA EKSPERIMEN NYATA"

    ringkasan = [
        "============================================================",
        "RINGKASAN ANALISIS PENDULUM FISIS BATANG",
        f"Sumber data      : {csv_path.relative_to(ROOT_DIR)} [{label_sumber}]",
        f"Geometri batang  : M = {m_rod:.4f} +/- {u_m:.4f} kg, L = {l_rod:.4f} +/- {u_l:.4f} m",
        f"I_cm geometris   : ({i_geom:.6f} +/- {u_i_geom:.6f}) kg.m^2  (k = {k_teori:.4f} m, k^2 = {k_sq_teori:.6f} m^2)",
        "------------------------------------------------------------",
        "HASIL REGRESI LINEARISASI (T^2 d vs d^2):",
        f"  Kemiringan m   : ({m_slope:.5f} +/- {u_m_slope:.5f}) s^2/m",
        f"  Titik potong c : ({c_int:.6f} +/- {u_c_int:.6f}) s^2.m",
        f"  Koef. det. R^2 : {reg['r_sq']:.6f}",
        f"  g regresi      : ({g_reg:.4f} +/- {u_g_reg:.4f}) m/s^2  (deviasi vs g_ref: {simpangan_g:+.2f}%)",
        f"  I_cm regresi   : ({i_reg:.6f} +/- {u_i_reg:.6f}) kg.m^2  (deviasi vs I_geom: {simpangan_i:+.2f}%)",
        "------------------------------------------------------------",
        "UJI VERIFIKASI & KONSISTENSI INTERNAL:",
        f"  1. Drift energi RK4 (30 deg, 10 s) : {verif['drift_energi_maks']:.3e}",
        f"  2. Titik konjugat d1={verif['d1']:.2f} m, d2={verif['d2']:.2f} m : T1={verif['t_d1']:.6f} s, T2={verif['t_d2']:.6f} s (|dT|={verif['selisih_T_konjugat']:.2e} s)",
        f"  3. Konsistensi Steiner komposit   : |dI| = {verif['selisih_steiner']:.3e} kg.m^2",
        "============================================================",
    ]

    teks_ringkasan = "\n".join(ringkasan)
    (OUTPUT_DIR / "ringkasan_hasil.txt").write_text(teks_ringkasan + "\n", encoding="utf-8")
    print(teks_ringkasan)


if __name__ == "__main__":
    main()

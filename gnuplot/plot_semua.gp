# Skrip Gnuplot 6.0 untuk visualisasi hasil simulasi dan analisis Pendulum Fisis Batang
# Jalankan dari root proyek: gnuplot gnuplot/plot_semua.gp

set encoding utf8
set grid lc rgb "#D0D7DE" lw 1 dt 3
set border lw 1.2
set key box opaque top left font ",10"

# Makro helper untuk mengekspor ke PDF dan PNG sekaligus
# Pemakaian: output diulang per gambar agar bersih di Windows/Gnuplot 6

# ==============================================================================
# GRAFIK 1: Linearisasi T^2*d terhadap d^2 (Metode K-5)
# ==============================================================================
set title "Linearisasi Pendulum Fisis: T^2 d terhadap d^2" font ",13"
set xlabel "Kuadrat Jarak Poros ke Pusat Massa, d^2 (m^2)" font ",11"
set ylabel "T^2 d (s^2{/Symbol \327}m)" font ",11"
set xrange [0:0.095]
set yrange [0.12:0.52]

set terminal pdfcairo enhanced size 15cm,10cm font "Arial,11"
set output "figures/fig1_linearisasi_T2d.pdf"
plot "output/linearisasi_T2d_vs_d2.dat" using 1:2:3 with yerrorbars pt 7 ps 1.1 lc rgb "#1F4E79" lw 1.5 title "Data uji (T^2 d {/Symbol \261} u)", \
     "" using 1:4 with lines lc rgb "#D95F02" lw 2.2 title "Regresi linier K-5"

set terminal pngcairo enhanced size 1200,800 font "Arial,12"
set output "figures/fig1_linearisasi_T2d.png"
replot

# ==============================================================================
# GRAFIK 2: Kurva Periode T(d) - Teori, Simulasi RK4, Pendulum Sederhana, & Data
# ==============================================================================
set title "Perbandingan Periode Ayunan T(d) dan Titik Konjugat" font ",13"
set xlabel "Jarak Poros ke Pusat Massa, d (m)" font ",11"
set ylabel "Periode Ayunan, T (s)" font ",11"
set key top right
set xrange [0.03:0.33]
set yrange [0.95:2.20]

# Garis vertikal penanda d_min = k = 0.1732 m
set arrow 1 from 0.1732,0.95 to 0.1732,2.20 nohead lc rgb "#6E7781" dt 2 lw 1.4
set label 1 "d_{min} = k = 0,173 m" at 0.178,1.98 tc rgb "#424A53" font ",10"

set terminal pdfcairo enhanced size 15cm,10cm font "Arial,11"
set output "figures/fig2_periode_vs_d.pdf"
plot "output/kurva_T_vs_d_halus.dat" using 1:2 with lines lc rgb "#1B9E77" lw 2.2 title "Teori linear T_0(d)", \
     "" using 1:3 with lines lc rgb "#D95F02" lw 2.0 dt 2 title "Simulasi RK4 (5 deg, teredam)", \
     "" using 1:4 with lines lc rgb "#7570B3" lw 1.6 dt 4 title "Pendulum sederhana 2{/Symbol p}sqrt(d/g)", \
     "output/kurva_T_vs_d_data.dat" using 1:2:3 with yerrorbars pt 7 ps 1.0 lc rgb "#1F4E79" lw 1.4 title "Data uji ({/Symbol \261} u_T)"

set terminal pngcairo enhanced size 1200,800 font "Arial,12"
set output "figures/fig2_periode_vs_d.png"
replot

unset arrow 1
unset label 1
set xrange [*:*]
set yrange [*:*]

# ==============================================================================
# GRAFIK 3: Batas Validasi Aproksimasi Sudut Kecil (Galat Relatif vs theta_0)
# ==============================================================================
set title "Batas Validasi Model Sudut Kecil terhadap Amplitudo Awal {/Symbol q}_0" font ",13"
set xlabel "Sudut Simpangan Awal, {/Symbol q}_0 (derajat)" font ",11"
set ylabel "Galat Relatif Periode terhadap RK4 Eksak (%)" font ",11"
set key top left
set xrange [0:63]
set yrange [-0.2:7.5]

# Garis batas toleransi 1%
set arrow 2 from 5,1.0 to 60,1.0 nohead lc rgb "#B42318" dt 2 lw 1.4
set label 2 "Batas galat 1% ({/Symbol q}_0 ≈ 23 deg)" at 8,1.35 tc rgb "#B42318" font ",10"

set terminal pdfcairo enhanced size 15cm,10cm font "Arial,11"
set output "figures/fig3_validasi_sudut_besar.pdf"
plot "output/validasi_sudut_besar.dat" using 1:5 with linespoints pt 7 ps 1.1 lc rgb "#D95F02" lw 2.2 title "Aproksimasi linear (sin {/Symbol q} ≈ {/Symbol q})", \
     "" using 1:6 with linespoints pt 5 ps 1.0 lc rgb "#1B9E79" lw 2.0 title "Koreksi analitik orde-4"

set terminal pngcairo enhanced size 1200,800 font "Arial,12"
set output "figures/fig3_validasi_sudut_besar.png"
replot

unset arrow 2
unset label 2
set xrange [*:*]
set yrange [*:*]

# ==============================================================================
# GRAFIK 4: Variasi Parameter ke-2 - Massa Tambahan m_b (Teorema Steiner)
# ==============================================================================
set title "Pengaruh Massa Tambahan di Ujung Batang terhadap T(d_0)" font ",13"
set xlabel "Jarak Poros ke Pusat Geometris Batang, d_0 (m)" font ",11"
set ylabel "Periode Ayunan, T (s)" font ",11"
set key top right
set xrange [0.05:0.32]
set yrange [1.15:1.56]

set terminal pdfcairo enhanced size 15cm,10cm font "Arial,11"
set output "figures/fig4_variasi_beban_steiner.pdf"
plot "output/variasi_beban_steiner.dat" using 1:2 with lines lc rgb "#1F4E79" lw 2.2 title "m_b = 0 g (batang polos)", \
     "" using 1:3 with lines lc rgb "#1B9E77" lw 2.2 title "m_b = 50 g", \
     "" using 1:4 with lines lc rgb "#D95F02" lw 2.2 title "m_b = 100 g", \
     "" using 1:5 with lines lc rgb "#E7298A" lw 2.2 title "m_b = 150 g"

set terminal pngcairo enhanced size 1200,800 font "Arial,12"
set output "figures/fig4_variasi_beban_steiner.png"
replot

set xrange [*:*]
set yrange [*:*]

# ==============================================================================
# GRAFIK 5: Deret Waktu theta(t) pada Sudut Besar (45 deg)
# ==============================================================================
set title "Respons Sudut {/Symbol q}(t) pada d = 0,20 m, {/Symbol q}_0 = 45 deg" font ",13"
set xlabel "Waktu, t (s)" font ",11"
set ylabel "Sudut Simpangan, {/Symbol q} (derajat)" font ",11"
set key top right
set xrange [0:8.2]
set yrange [-55:72]

set terminal pdfcairo enhanced size 15cm,10cm font "Arial,11"
set output "figures/fig5_deret_waktu_theta.pdf"
plot "output/deret_waktu_theta.dat" using 1:2 with lines lc rgb "#7570B3" lw 1.6 dt 2 title "Model linear (tanpa redaman)", \
     "" using 1:3 with lines lc rgb "#1B9E79" lw 2.0 title "Model non-linear RK4 (tanpa redaman)", \
     "" using 1:4 with lines lc rgb "#D95F02" lw 2.0 title "Model non-linear RK4 (redaman {/Symbol z}=0,015)"

set terminal pngcairo enhanced size 1200,800 font "Arial,12"
set output "figures/fig5_deret_waktu_theta.png"
replot

# ==============================================================================
# GRAFIK 6: Validasi Lintas-Solver Python RK4 vs MATLAB ode45
# ==============================================================================
set terminal pdfcairo enhanced size 15cm,13cm font "Arial,11"
set output "figures/fig6_validasi_matlab.pdf"
set multiplot layout 2,1 title "Validasi Lintas-Solver: Python RK4 vs MATLAB ode45 ({/Symbol q}_0 = 45 deg, d = 0,20 m)" font ",12"

set lmargin at screen 0.13
set rmargin at screen 0.96

# Panel atas: Overlay kurva
unset title
set xlabel ""
set ylabel "Sudut {/Symbol q} (derajat)" font ",10"
set xrange [0:8.2]
set yrange [-55:72]
set key top right font ",9"
plot "output/validasi_matlab_deret_waktu.dat" using 1:2 with lines lc rgb "#1B9E77" lw 2.2 title "Python RK4 (tak teredam)", \
     "" using 1:3 with lines lc rgb "#1F4E79" lw 1.6 dt 2 title "MATLAB ode45 (tak teredam)", \
     "" using 1:5 with lines lc rgb "#D95F02" lw 2.2 title "Python RK4 (teredam {/Symbol z}=0,015)", \
     "" using 1:6 with lines lc rgb "#7570B3" lw 1.6 dt 2 title "MATLAB ode45 (teredam {/Symbol z}=0,015)"

# Panel bawah: Residual (Python - MATLAB) dalam 10^-5 deg
set xlabel "Waktu, t (s)" font ",10"
set ylabel "Residual ({/Symbol \264}10^{-5} deg)" font ",10"
set xrange [0:8.2]
set yrange [-6.5:6.5]
set key top right font ",9"
plot "output/validasi_matlab_deret_waktu.dat" using 1:($4*1e5) with lines lc rgb "#1B9E77" lw 1.5 title "Residual tak teredam (RMSE = 2,88e-5 deg)", \
     "" using 1:($7*1e5) with lines lc rgb "#D95F02" lw 1.4 dt 2 title "Residual teredam (RMSE = 2,88e-5 deg)"

unset multiplot
set output

# Versi PNG
set terminal pngcairo enhanced size 1200,1040 font "Arial,12"
set output "figures/fig6_validasi_matlab.png"
set multiplot layout 2,1 title "Validasi Lintas-Solver: Python RK4 vs MATLAB ode45 ({/Symbol q}_0 = 45 deg, d = 0,20 m)" font ",13"

set lmargin at screen 0.13
set rmargin at screen 0.96

unset title
set xlabel ""
set ylabel "Sudut {/Symbol q} (derajat)" font ",11"
set xrange [0:8.2]
set yrange [-55:72]
set key top right font ",10"
plot "output/validasi_matlab_deret_waktu.dat" using 1:2 with lines lc rgb "#1B9E77" lw 2.2 title "Python RK4 (tak teredam)", \
     "" using 1:3 with lines lc rgb "#1F4E79" lw 1.6 dt 2 title "MATLAB ode45 (tak teredam)", \
     "" using 1:5 with lines lc rgb "#D95F02" lw 2.2 title "Python RK4 (teredam {/Symbol z}=0,015)", \
     "" using 1:6 with lines lc rgb "#7570B3" lw 1.6 dt 2 title "MATLAB ode45 (teredam {/Symbol z}=0,015)"

set xlabel "Waktu, t (s)" font ",11"
set ylabel "Residual ({/Symbol \264}10^{-5} deg)" font ",11"
set xrange [0:8.2]
set yrange [-6.5:6.5]
set key top right font ",10"
plot "output/validasi_matlab_deret_waktu.dat" using 1:($4*1e5) with lines lc rgb "#1B9E77" lw 1.5 title "Residual tak teredam (RMSE = 2,88e-5 deg)", \
     "" using 1:($7*1e5) with lines lc rgb "#D95F02" lw 1.4 dt 2 title "Residual teredam (RMSE = 2,88e-5 deg)"

unset multiplot
set output

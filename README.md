# Studi Kasus Dinamika Rotasi: Pendulum Fisis Batang

Proyek terintegrasi untuk tugas studi kasus Dinamika Rotasi menggunakan **Python** (simulasi ODE RK4, regresi kovarians K-5, propagasi ketidakpastian GUM), **MATLAB** (validasi lintas-*solver* `ode45` & `polyfit`), **Gnuplot** (visualisasi grafik), dan **LaTeX** (laporan paper satu kolom).

## Anggota Kelompok
- **Hasyidan Asyrof Mutahajjid** (NRP: 2042261041)
- **Athiyyah Celeste Azura** (NRP: 2042261114)
- *Dosen Pengampu:* Ahmad Radhy, S.Si., M.Si. — Departemen Teknik Instrumentasi, Fakultas Vokasi, ITS

## Struktur Proyek
- `config_kasus.json` — Seluruh parameter fisis batang, instrumen ukur, dan skenario simulasi (mudah diubah tanpa menyunting kode).
- `src/simulasi_pendulum.py` — Skrip Python standar (tanpa dependensi eksternal) untuk simulasi RK4, uji verifikasi internal, regresi K-5, ketidakpastian GUM, dan ekspor `.dat`.
- `matlab/validasi_ode45.m` — Skrip MATLAB R2025a untuk validasi lintas-*solver* (`ode45` Dormand-Prince + `Events` lintasan nol, metrik RMSE/MAE/NRMSE, dan `polyfit`).
- `gnuplot/plot_semua.gp` — Skrip Gnuplot 6.0 untuk menghasilkan 6 grafik publikasi (`fig1`–`fig6` dalam format `.pdf` & `.png`) di folder `figures/`.
- `data/` — Berkas data uji (`data_uji_sintetik.csv`, atau `pengukuran_eksperimen.csv` bila menggunakan data ukur nyata).
- `output/` — Keluaran numerik `.dat` dan ringkasan hasil (`ringkasan_hasil.txt`, `ringkasan_validasi_matlab.txt`).
- `report/laporan_pendulum_fisis.tex` & `report/referensi.bib` — Sumber LaTeX laporan lengkap beserta daftar pustaka.
- `.vscode/` — Konfigurasi VS Code (`settings.json`, `tasks.json`, `launch.json`, `extensions.json`).

## Cara Menjalankan Ulang dari Awal
Jalankan secara berurutan dari direktori utama proyek:

1. **Simulasi & Pengolahan Python:**
   ```powershell
   python src/simulasi_pendulum.py
   ```
   *(Atau di komputer ini: `C:\Users\pokky\AppData\Roaming\uv\python\cpython-3.15-windows-x86_64-none\python.exe src/simulasi_pendulum.py`)*
2. **Validasi Lintas-Solver MATLAB:**
   ```powershell
   matlab -batch "run('matlab/validasi_ode45.m')"
   ```
3. **Visualisasi Grafik Gnuplot:**
   ```powershell
   gnuplot gnuplot/plot_semua.gp
   ```
4. **Kompilasi Laporan LaTeX:**
   ```powershell
   pdflatex -output-directory=report/build report/laporan_pendulum_fisis.tex
   bibtex report/build/laporan_pendulum_fisis
   pdflatex -output-directory=report/build report/laporan_pendulum_fisis.tex
   pdflatex -output-directory=report/build report/laporan_pendulum_fisis.tex
   ```

Di VS Code, buka folder `pendulum-fisis-batang` (`File -> Open Folder...`) lalu tekan `Ctrl + Shift + B` untuk menjalankan Python + Gnuplot, atau jalankan Task **5. Validasi Lintas-Solver MATLAB R2025a (ode45)** melalui `Terminal -> Run Task...`.

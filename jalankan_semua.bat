@echo off
cd /d "%~dp0"
echo [1/2] Menjalankan simulasi dan analisis Python...
"C:\Users\pokky\AppData\Roaming\uv\python\cpython-3.15-windows-x86_64-none\python.exe" "src\simulasi_pendulum.py"
if errorlevel 1 (
    echo [ERROR] Python gagal dijalankan.
    pause
    exit /b 1
)

echo [2/2] Membuat grafik Gnuplot...
"C:\Program Files\gnuplot\bin\gnuplot.exe" "gnuplot\plot_semua.gp"
if errorlevel 1 (
    echo [ERROR] Gnuplot gagal dijalankan.
    pause
    exit /b 1
)

echo.
echo [SUKSES] Semua data di output\ dan grafik di figures\ berhasil diperbarui!
pause

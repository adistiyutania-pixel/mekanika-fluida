# mekanika-fluida
EAS Fisika Terapan Kelas 1C dengan anggota kelompok: Adisti Yutania Putri (2042261077) dan Balinda Nona Dinar Nareswari (2042261106) dengan Dosen Mata Kuliah Fisika Terapan: Pak Ahmad Radhy, S.Si., M.Si.

# Analisis Aliran Tak Tunak dan Efek Hisap pada Pipa Sedot Semprotan Nyamuk Pompa Tangan

Tugas Besar Fisika Terapan: Mekanika Fluida
Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember (ITS)

**Penulis:** Adisti Yutania P (2042261077) · Balinda Nona D N (2042261106)

Repositori ini berisi kode simulasi, skrip validasi, skrip grafik, dan naskah LaTeX untuk paper tentang dinamika aliran cairan pada semprotan nyamuk pompa tangan (*flit gun*) selama satu kali dorongan piston. Semua angka, tabel, dan grafik di paper dibuat otomatis dari kode, jadi seluruh hasil bisa diulang dengan satu perintah.

---

## Ringkasan

Saat piston didorong, udara keluar dari nosel kecil dengan kecepatan tinggi. Tekanan di ujung pipa sedot turun, sehingga cairan naik dari tabung lalu disemburkan. Penelitian ini memodelkan proses tersebut sebagai **aliran tak tunak satu dimensi** dengan memperhitungkan:

- kontinuitas udara di silinder dan nosel,
- penurunan tekanan hisap $\Delta p_s = C\,\tfrac12\rho_a v_j^2$ dengan faktor hisap $C$ dari data eksperimen,
- berat kolom cairan, rugi masuk, dan gesekan laminar Hagen–Poiseuille,
- dua tahap gerak: meniskus naik, lalu cairan menyembur.

Persamaan diselesaikan dengan **Runge–Kutta orde 4 (RK4)** di Python, lalu divalidasi secara independen dengan **`ode45`** (MATLAB/GNU Octave). Grafiknya dibuat dengan **Gnuplot**.

### Hasil utama (kondisi acuan)

| Besaran | Nilai |
|---|---|
| Kecepatan jet kritis | 25,51 m/s |
| Keterlambatan semprot akibat inersia | 90,5 ms |
| Volume cairan per dorongan | 0,128 mL |
| Rasio terhadap model statis (kuasi-tunak) | 0,927 |
| Orde konvergensi RK4 teramati | 4,05 |
| Galat kesetimbangan energi | 0,00057 % |
| Selisih relatif maks. terhadap `ode45` | 1,65 × 10⁻⁴ (7 kasus, semua lulus) |

Dari eksperimen numerik:
- Nosel 3,0 mm menghasilkan volume per dorongan **4,08 kali** lebih banyak daripada nosel 4,0 mm.
- Kenaikan tinggi angkat dari 2 cm ke 6 cm menurunkan volume sebesar **58,4 %**. Inilah sebabnya semprotan melemah ketika isi tabung tinggal sedikit.

---

## Struktur Repositori

```
.
├── semprot_sim.py        # Simulasi utama (RK4), verifikasi, eksperimen numerik, Monte Carlo
├── validasi_matlab.m     # Validasi independen dengan ode45 (MATLAB / GNU Octave)
├── persamaan.m           # Persamaan gerak untuk ode45
├── sci.m, koma.m         # Fungsi bantu format angka untuk tabel LaTeX
├── plot_figures.gp       # Skrip Gnuplot untuk semua grafik
├── paper.tex             # Naskah paper (LaTeX)
├── Makefile              # Menjalankan seluruh alur dengan satu perintah
├── data/                 # [dibuat otomatis] data numerik .dat
├── gambar/               # [dibuat otomatis] grafik PDF
├── hasil.tex             # [dibuat otomatis] angka hasil untuk paper
├── tab_*.tex             # [dibuat otomatis] isi tabel paper
└── validasi_ringkas.tex  # [dibuat otomatis] ringkasan validasi
```

---

## Kebutuhan Perangkat Lunak

| Perangkat lunak | Versi yang diuji | Kegunaan |
|---|---|---|
| Python 3 + NumPy | Python 3.13, NumPy 2.5 | Simulasi RK4 |
| GNU Octave **atau** MATLAB | Octave 8.4.0 | Validasi `ode45` |
| Gnuplot (terminal `pdfcairo`) | 6.0 | Grafik |
| LaTeX (`pdflatex`) + paket `tikz`, `booktabs`, `enumitem`, `tabularx`, `caption`, `xurl` | TeX Live | Kompilasi paper |
| GNU Make | — | Otomatisasi alur |

Instalasi di Ubuntu/Debian:

```bash
sudo apt install python3-numpy octave gnuplot texlive-latex-extra texlive-pictures make
```

Catatan: NumPy versi 2.0 ke atas diperlukan karena kode memakai `np.trapezoid`.

---

## Cara Menjalankan

Jalankan seluruh alur (simulasi → validasi → grafik → paper):

```bash
make
```

Atau jalankan per tahap:

```bash
python3 semprot_sim.py                      # 1. Simulasi dan verifikasi
octave --no-gui --quiet validasi_matlab.m   # 2. Validasi ode45 (atau: matlab -batch validasi_matlab)
gnuplot plot_figures.gp                     # 3. Grafik (hanya jika validasi lulus)
pdflatex paper.tex && pdflatex paper.tex    # 4. Kompilasi paper
```

Untuk menghapus semua berkas hasil lalu mengulang dari awal:

```bash
make clean && make
```

Kalau memakai MATLAB, ganti baris `OCTAVE = ...` di `Makefile` menjadi `matlab -batch validasi_matlab`.

---

## Keterulangan Hasil

- Semua parameter dikumpulkan dalam kamus `CONFIG` di bagian atas `semprot_sim.py`, lengkap dengan sumber tiap nilai.
- Simulasi Monte Carlo memakai *seed* tetap (`SEED = 42`), sehingga hasilnya identik setiap kali dijalankan.
- Angka di paper dibaca dari `hasil.tex` dan tabel dari `tab_*.tex`, tidak diketik manual.
- Skrip validasi tidak memakai kode Python sama sekali. Persamaan ditulis ulang dan diselesaikan dengan pemecah yang berbeda.

---

## Mengganti Parameter

Ubah nilai di `CONFIG` pada `semprot_sim.py`, lalu jalankan `make`. Semua angka, tabel, dan grafik di paper akan ikut berubah.

> **Penting:** parameter di `validasi_matlab.m` (struktur `P`) sengaja ditulis terpisah agar validasinya benar-benar independen. Jika `CONFIG` diubah, ubah juga nilai yang sama di `P`.

Parameter yang **belum** memiliki sumber literatur dan sebaiknya diukur langsung dengan jangka sorong:

| Parameter | Nilai sekarang |
|---|---|
| Diameter piston `D_p` | 35 mm |
| Diameter dalam pipa sedot `d_t` | 1,0 mm |
| Kedalaman celup pipa `s` | 2 cm |

---

## Sumber Data Parameter

| Parameter | Sumber |
|---|---|
| Sifat air dan udara 20 °C | Çengel & Cimbala (2018), *Fluid Mechanics: Fundamentals and Applications*, 4th ed. |
| Koefisien rugi masuk K = 0,8 | Munson dkk. (2013), *Fundamentals of Fluid Mechanics*, 7th ed. |
| Faktor hisap C ≈ 1,0 (0,52–1,0) | Hattori & Yamagishi (2007), *J. Chem. Eng. Japan* 40(9):724–729, [doi:10.1252/jcej.07WE049](https://doi.org/10.1252/jcej.07WE049) |
| Kecepatan tangan puncak 1,0–1,6 m/s | Resnick & Chaffin (1996), *Human Factors* 38(1):114–129, [doi:10.1518/001872096778940778](https://doi.org/10.1518/001872096778940778) |
| Dimensi semprotan Flit (31,8 × 12,1 × 8,9 cm) | [Science History Institute, Digital Collections](https://digital.sciencehistory.org/works/2z10wr14g) |
| Sensor tekanan MPXV5004DP | Datasheet Freescale MPxx5004, Rev. 12.1 (2015) |
| ADC sel beban HX711 | Datasheet Avia Semiconductor HX711, V2.0 |

Daftar pustaka lengkap ada di `paper.tex`.

---

## Lisensi

Dibuat untuk keperluan tugas akademik. Silakan gunakan dan modifikasi dengan mencantumkan sumber.

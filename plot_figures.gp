# plot_figures.gp -- dijalankan SETELAH validasi_matlab.m menyatakan semua kasus lulus.
# Jalankan: gnuplot plot_figures.gp
set terminal pdfcairo enhanced font "Helvetica,11" size 5in,3.0in
set encoding utf8
set grid lc rgb "#dddddd" lw 0.8
set border lw 1.0
set key box opaque samplen 2.5 spacing 1.1
set decimalsign ","
system("mkdir -p gambar")
c1 = "#1f5fb4"; c2 = "#d62728"; c3 = "#2ca02c"; c4 = "#9467bd"; c5 = "#ff7f0e"

# ---------- Gambar 2: selisih Python - MATLAB/Octave ----------
set output "gambar/selisih_validasi.pdf"
set title "Validasi: selisih u_{Python} - u_{ode45} (kondisi acuan)"
set xlabel "Waktu t (s)"
set ylabel "Selisih kecepatan cairan (10^{-6} m/s)"
set key top right
plot "data/selisih_acuan.dat" u 1:($2*1e6) w l lw 1.2 lc rgb c1 title "u_{Python} - u_{ode45}", \
     0 w l dt 2 lw 1.2 lc rgb "black" notitle

# ---------- Gambar 3: transien acuan ----------
set output "gambar/acuan_transien.pdf"
set title "Transien satu dorongan acuan (d_n = 3,5 mm, h = 4 cm, T = 0,50 s)"
set ylabel "Kecepatan jet udara v_j (m/s)"
set y2label "Debit semprotan Q (mL/s)"
set ytics nomirror; set y2tics; set y2range [0:*]
set key top right
plot "data/acuan.dat" u 1:2 w l lw 2.2 lc rgb c1 title "v_j(t)", \
     "" u 1:6 axes x1y2 w l lw 2.2 dt 2 lc rgb c2 title "Q(t)"
unset y2label; unset y2tics; set ytics mirror

# ---------- Gambar 4: meniskus dan kecepatan cairan ----------
set output "gambar/acuan_meniskus.pdf"
set title "Kenaikan meniskus z(t) dan kecepatan cairan u(t) di pipa sedot"
set ylabel "Tinggi meniskus z (cm)"
set y2label "Kecepatan cairan u (m/s)"
set ytics nomirror; set y2tics; set autoscale y2
set key at graph 0.98, graph 0.55 right
plot "data/acuan.dat" u 1:($4*100) w l lw 2.2 lc rgb c3 title "z(t)", \
     4 w l dt 3 lw 1.2 lc rgb "black" title "ujung pipa h = 4 cm", \
     "" u 1:5 axes x1y2 w l lw 2.2 dt 2 lc rgb c4 title "u(t)"
unset y2label; unset y2tics; set ytics mirror

# ---------- Gambar 5-7: eksperimen terkendali ----------
set key top right vertical
set ylabel "Debit semprotan Q (mL/s)"
set output "gambar/variasi_dn.pdf"
set title "Eksperimen Terkendali 1: pengaruh diameter nosel d_n"
plot "data/var_dn_0.dat" u 1:6 w l lw 2 lc rgb c5 title "d_n = 3,0 mm", \
     "data/var_dn_1.dat" u 1:6 w l lw 2 lc rgb c1 title "d_n = 3,5 mm (acuan)", \
     "data/var_dn_2.dat" u 1:6 w l lw 2 lc rgb c3 title "d_n = 4,0 mm"

set output "gambar/variasi_h.pdf"
set title "Eksperimen Terkendali 2: pengaruh tinggi angkat h (permukaan cairan turun)"
plot "data/var_h_0.dat" u 1:6 w l lw 2 lc rgb c5 title "h = 2 cm", \
     "data/var_h_1.dat" u 1:6 w l lw 2 lc rgb c1 title "h = 4 cm (acuan)", \
     "data/var_h_2.dat" u 1:6 w l lw 2 lc rgb c3 title "h = 6 cm"

set output "gambar/variasi_T.pdf"
set title "Eksperimen Terkendali 3: pengaruh durasi dorongan T"
plot "data/var_T_0.dat" u 1:6 w l lw 2 lc rgb c5 title "T = 0,30 s", \
     "data/var_T_1.dat" u 1:6 w l lw 2 lc rgb c1 title "T = 0,50 s (acuan)", \
     "data/var_T_2.dat" u 1:6 w l lw 2 lc rgb c3 title "T = 0,80 s"

# ---------- Gambar 8: konvergensi ----------
Eref = real(system("awk '{print $2}' data/acuan_ref.dat"))
set output "gambar/konvergensi.pdf"
set title "Konvergensi RK4 terhadap solusi analitik (kolom penuh, v_j = 50 m/s)"
set logscale xy
set format y "10^{%L}"; set format x "%g"
set xlabel "Langkah waktu {/Symbol D}t (s)"
set ylabel "Galat maksimum |u_{RK4} - u_{eksak}| (m/s)"
set key bottom right
set xrange [0.0008:0.01]
plot "data/konvergensi_rk4.dat" u 1:2 w lp pt 7 ps 0.8 lw 2 lc rgb c1 title "RK4 (Python)", \
     Eref*(x/0.008)**4 dt 2 lw 1.2 lc rgb "black" title "acuan kemiringan 4"
unset logscale; set format y "%g"; set autoscale x

# ---------- Gambar 9: limit kuasi-tunak ----------
set output "gambar/kuasi_tunak.pdf"
set title "Uji limit kuasi-tunak: rasio volume model dinamik terhadap model aljabar"
set logscale x
set xlabel "Durasi dorongan T (s), amplitudo v_j dibuat tetap"
set ylabel "V_{dinamik} / V_{kuasi-tunak}"
set yrange [0.5:1.05]
set key bottom right
plot "data/kuasi_tunak.dat" u 1:2 w lp pt 7 ps 0.8 lw 2 lc rgb c1 title "model dinamik", \
     1 dt 2 lw 1.2 lc rgb "black" title "limit kuasi-tunak"
unset logscale; set autoscale y

# ---------- Gambar 10: anggaran energi ----------
set output "gambar/energi.pdf"
set title "Anggaran energi mekanik kumulatif kolom cairan (kondisi acuan)"
set xlabel "Waktu t (s)"
set ylabel "Energi kumulatif (mJ)"
set key default
set key box opaque at graph 0.98, graph 0.55 right samplen 2.5 spacing 1.1
plot "data/energi_acuan.dat" u 1:2 w l lw 2.4 lc rgb "black" title "W_s (kerja hisap jet)", \
     "" u 1:3 w l lw 2 lc rgb c3 title "W_g (gravitasi)", \
     "" u 1:4 w l lw 2 lc rgb c2 title "E_f (gesekan viskos)", \
     "" u 1:5 w l lw 2 lc rgb c5 title "E_k (rugi masuk)", \
     "" u 1:6 w l lw 2 lc rgb c4 title "E_o (energi kinetik semburan)"

# ---------- Gambar 11: Monte Carlo ----------
set output "gambar/monte_carlo.pdf"
set title "Sebaran volume per dorongan, 1000 dorongan acak (seed 42)"
set xlabel "Volume per dorongan V (mL)"
set ylabel "Frekuensi"
set style fill solid 0.6 border lc rgb "black"
set boxwidth 0.9 relative
plot "data/monte_carlo.dat" u 1:2 w boxes lc rgb c4 notitle

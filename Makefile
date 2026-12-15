# Alur: (1) simulasi Python -> (2) validasi MATLAB/Octave -> (3) grafik Gnuplot -> (4) LaTeX
# Jika memakai MATLAB, ganti baris OCTAVE dengan:  matlab -batch validasi_matlab
OCTAVE = octave --no-gui --quiet validasi_matlab.m

all: paper.pdf

hasil.tex: semprot_sim.py
	python3 semprot_sim.py

tab_validasi.tex: hasil.tex validasi_matlab.m persamaan.m
	$(OCTAVE)

gambar/.selesai: tab_validasi.tex plot_figures.gp
	gnuplot plot_figures.gp
	touch gambar/.selesai

paper.pdf: paper.tex hasil.tex tab_validasi.tex gambar/.selesai
	pdflatex -interaction=nonstopmode paper.tex
	pdflatex -interaction=nonstopmode paper.tex

clean:
	rm -rf data gambar hasil.tex tab_*.tex validasi_ringkas.tex *.aux *.log *.out paper.pdf

# Plots the reconstruction error of reconstruction-demo for a chirp across the band.
# Run with "make demo/reconstruction.pdf" (from the repository root).
set terminal pdf size 8,4
set title "Polyphase filter bank round trip: reconstruction error for a chirp"
set xlabel "frequency (cycles per sample)"
set ylabel "|output - input| (dB, signal at 0 dB)"
set yrange [-140:30]
set xrange [-0.5:0.5]
set grid
set key top right horizontal
plot "reconstruction.data" using 1:2 with lines title "critically sampled", \
     "reconstruction.data" using 1:3 with lines title "2x oversampled"

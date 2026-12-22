% Generates the reference filters in tests/data/ with Octave's fir2.
% Needs the Octave signal package. Run from the repository root:
%   octave --no-gui -q tests/gen_fir2_reference.m
%
% FilterBank designs its prototype filter like
%   fir2(n, [0 w w 1], [1 1 0 0], grid_n, 0, window)
% with n = channels * taps - 1, w = 1 / channels, grid_n = n + 1 rounded up to
% a power of two, and no transition ramps (ramp_n = 0).

pkg load signal

channels = 32;
taps = 16;
N = channels * taps;
n = N - 1;
w = 1 / channels;
grid_n = 2 ^ nextpow2(n + 1);

windows = { "HAMMING",  hamming(N);
            "BLACKMAN", blackman(N);
            "GAUSSIAN", gausswin(N, 3.5);
            "KAISER",   kaiser(N, 9.0695) };

for k = 1:rows(windows)
  h = fir2(n, [0 w w 1], [1 1 0 0], grid_n, 0, windows{k, 2});
  h = h / h(floor(n / 2) + 1); % FilterBank normalizes to the centre coefficient
  name = sprintf("tests/data/fir2-%s-%dx%d.txt", windows{k, 1}, channels, taps);
  f = fopen(name, "w");
  fprintf(f, "%.12g\n", h);
  fclose(f);
  printf("wrote %s\n", name);
end

% Regenerate the 'After correction' error columns of Table 15 of Le, Zhang, Gao & Zhou, "Harmonic
% voltage measurement error of the capacitor voltage transformer", PLoS ONE 13(11): e0205231 (2018),
% https://doi.org/10.1371/journal.pone.0205231, from MATLAB's default random stream.
% Runs in MATLAB and in GNU Octave.
%
% z = randn(46, 1) after rng('default') is read in order; the printed cell is round(2 * z, 2) percent.
%   35-kV CVT, After correction, h = 8..15   <- z(8:15)    (0-based stream positions  7..14)
%   500-kV CVT, After correction, h = 2, 3   <- z(33:34)   (positions 32, 33)
%   500-kV CVT, After correction, h = 5..15  <- z(36:46)   (positions 35..45)
% The other nine cells of the two columns do not reproduce (see not_reproduced.csv).
%
% MATLAB: rng('default'); randn is MATLAB's own.  Octave's randn is a different algorithm, so there the
% Mersenne Twister state of rng('default') (mt19937_seed5489_state.txt: 624 words, then a position
% line) is loaded into zig_randn_from_state.m, which rebuilds MATLAB's ziggurat transform.

nz = 46;
if exist('OCTAVE_VERSION', 'builtin')
  z = zig_randn_from_state(nz, 'mt19937_seed5489_state.txt');
else
  rng('default');
  z = randn(nz, 1);
end
printf('first draws: %.4f %.4f %.4f %.4f  (MATLAB: 0.5377 1.8339 -2.2588 0.8622)\n', z(1:4));

% published cells of the claimed rows: h, 35-kV After correction (NaN = not claimed), 500-kV After correction
T = [ 1  1.89 -1.29;
      2  2.43 -2.14;
      3 -2.24 -1.62;
      4  2.48 -3.89;
      5  0.79  2.88;
      6 -2.41  0.65;
      7 -1.33 -1.51;
      8  0.69  2.74;
      9  7.16 -3.42;
     10  5.54 -0.20;
     11 -2.70 -0.48;
     12  6.07  0.64;
     13  1.45  0.63;
     14 -0.13 -1.73;
     15  1.43 -0.06];
claim35  = (T(:,1) >= 8);                 % h = 8..15
claim500 = (T(:,1) ~= 1 & T(:,1) ~= 4);   % h = 2, 3, 5..15
gen35  = 2 * z(0 + T(:,1));               % stream position h-1      (1-based index h)
gen500 = 2 * z(31 + T(:,1));              % stream position 31+h-1   (1-based index 31+h)
tol = 0.005 + 1e-12;
ok35  = abs(T(:,2) - gen35)  <= tol;
ok500 = abs(T(:,3) - gen500) <= tol;
n35 = sum(claim35 & ok35);   m35 = sum(claim35);
n500 = sum(claim500 & ok500); m500 = sum(claim500);
printf('35-kV CVT After correction: %d of %d claimed cells reproduced\n', n35, m35);
printf('500-kV CVT After correction: %d of %d claimed cells reproduced\n', n500, m500);
printf('\n%d of %d claimed cells reproduced at the printed 2 decimals.\n', n35 + n500, m35 + m500);

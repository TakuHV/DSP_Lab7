//-------------------------------------------------------
// Exercise 5: DFT of x(n) = sin(2*pi*2*n/N), N = 20
mprintf("=== EXERCISE 5: DFT OF A SAMPLED SINE ===\n");
N = 20; n = 0:N-1; k = 0:N-1;
x = sin(2*%pi*2*n/N);
X = clean(fft(x));
idx = find(abs(X) > 1e-9) - 1;         // non-zero bins (0-based)
for kk = idx
    mprintf("X(%d) = %g %+gj\n", kk, real(X(kk+1)), imag(X(kk+1)));
end
mprintf("All other X(k) = 0\n");
scf(5); clf();
subplot(3,1,1); stem_plot(n, x, "blue");
xtitle("x(n) = sin(2*pi*2n/20)", "n", "x(n)"); xgrid(color("gray"));
subplot(3,1,2); stem_plot(k, abs(X), "red");
xtitle("|X(k)|", "k", "|X(k)|"); xgrid(color("gray"));
subplot(3,1,3); stem_plot(k, imag(X), "magenta");
xtitle("Im{X(k)}  (Re{X(k)} = 0)", "k", "Im{X(k)}"); xgrid(color("gray"));
//-------------------------------------------------------

//-------------------------------------------------------
// Common helper: draw a discrete-time stem plot
// n   : time / frequency index vector
// x   : sample values (real)
// col : color name, e.g. "blue", "red"
// h   : handle of the stems (used for the legend)
function h = stem_plot(n, x, col)
    plot2d3(n, x, color(col));               // vertical stems
    h = gce(); h = h.children; h.thickness = 2;
    plot(n, x, ".");                          // endpoint markers
    e = gce(); e.children.mark_foreground = color(col);
    e.children.mark_size = 6;
endfunction
// Direct DFT by definition: X(k) = sum x(n) W_N^(kn)
function X = dft_direct(x)
    N = length(x);
    n = 0:N-1; k = (0:N-1)';
    W = exp(-%i*2*%pi*k*n/N);                // N x N DFT matrix
    X = (W * x(:)).';                          // row vector
endfunction
//-------------------------------------------------------

//-------------------------------------------------------
// Exercise 1: DFT of 2-point and 4-point signals
mprintf("=== EXERCISE 1: DFT BY HAND - VERIFICATION ===\n");
xa = [20, 5];
xb = [3, 2, 5, 1];
Xa = clean(dft_direct(xa));   Xa_fft = clean(fft(xa));
Xb = clean(dft_direct(xb));   Xb_fft = clean(fft(xb));
disp(Xa,     "(a) X(k) by definition =");
disp(Xa_fft, "(a) X(k) by fft()      =");
disp(Xb,     "(b) X(k) by definition =");
disp(Xb_fft, "(b) X(k) by fft()      =");
// Inverse check: ifft must return the original signals
disp(clean(ifft(Xb_fft)), "(b) ifft(X) =");
//-------------------------------------------------------

//-------------------------------------------------------
// Exercise 2: missing odd DFT samples of a 9-point real signal
mprintf("=== EXERCISE 2: CONJUGATE SYMMETRY ===\n");
N = 9;
X = zeros(1, N);                       // X(k) stored at X(k+1)
X(0+1) = 3.1;
X(2+1) = 2.5 + 4.6*%i;
X(4+1) = -1.7 + 5.2*%i;
X(6+1) = 9.3 + 6.3*%i;
X(8+1) = 5.5 - 8.0*%i;
// Real x(n)  =>  X(k) = conj( X(N-k) )
for k = 1:2:N-1
    X(k+1) = conj(X(N-k+1));
    mprintf("X(%d) = %6.2f %+6.2fj\n", k, real(X(k+1)), imag(X(k+1)));
end
// Check: the inverse DFT must be a real signal
x = ifft(X);
mprintf("max |Im{x(n)}| = %g\n", max(abs(imag(x))));
disp(real(x), "x(n) = ");
//-------------------------------------------------------

//-------------------------------------------------------
// Exercise 3: modulation property  W_N^(-ln) x(n) <-> X((k-l))_N
mprintf("=== EXERCISE 3: CIRCULAR FREQUENCY SHIFT ===\n");
N = 5; n = 0:N-1; k = 0:N-1;
X  = [5, 6, 1, 2, 9];
x  = ifft(X);                          // recover x(n)
W5 = exp(-%i*2*%pi/N);
g  = (W5 .^ (-2*n)) .* x;              // g(n) = W5^(-2n) x(n)
G  = clean(fft(g));                    // DFT of g(n)
G_prop = X(modulo(k - 2 + N, N) + 1);  // property: G(k) = X((k-2))_5
disp(G,      "G(k) computed by fft = ");
disp(G_prop, "G(k) from property   = ");
// Plot X(k) and G(k)
scf(3); clf();
subplot(2,1,1); stem_plot(k, X, "blue");
xtitle("X(k)", "k", "X(k)"); xgrid(color("gray"));
a = gca(); a.data_bounds = [-0.5, 0; 4.5, 10];
a.x_ticks = tlist(["ticks", "locations", "labels"], k, string(k));
subplot(2,1,2); stem_plot(k, real(G), "red");
xtitle("G(k) = X((k-2))_5", "k", "G(k)"); xgrid(color("gray"));
a = gca(); a.data_bounds = [-0.5, 0; 4.5, 10];
a.x_ticks = tlist(["ticks", "locations", "labels"], k, string(k));
//-------------------------------------------------------

//-------------------------------------------------------
// Exercise 4: 4-point circular convolution
mprintf("=== EXERCISE 4: CIRCULAR CONVOLUTION ===\n");
g = [1, 2, 1, -1];
h = [0, 1/3, -1/3, 1/3];
N = 4; y = zeros(1, N);
for n = 0:N-1
    for m = 0:N-1
        y(n+1) = y(n+1) + g(m+1) * h(modulo(n - m + N, N) + 1);
    end
end
disp(clean(y), "y(n) direct           = ");
disp(clean(real(ifft(fft(g) .* fft(h)))), "y(n) = IDFT{G(k)H(k)} = ");
//-------------------------------------------------------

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

//-------------------------------------------------------
// Exercise 6: circular convolution - direct vs DFT
function y = circconv_direct(x, h)
    N = length(x);
    if length(h) <> N then
        error("circconv_direct: x and h must have the same length");
    end
    y = zeros(1, N);
    for n = 0:N-1
        for m = 0:N-1
            // h((n-m))_N : circular (modulo-N) index
            y(n+1) = y(n+1) + x(m+1) * h(modulo(n - m + N, N) + 1);
        end
    end
endfunction

function y = circconv_fft(x, h)
    N = length(x);
    if length(h) <> N then
        error("circconv_fft: x and h must have the same length");
    end
    // y(n) = IDFT{ X(k) H(k) }
    y = ifft(fft(matrix(x, 1, N)) .* fft(matrix(h, 1, N)));
    if isreal(x) & isreal(h) then
        y = real(y);                   // remove round-off imaginary part
    end
endfunction

// Testcases
mprintf("=== EXERCISE 6: CIRCULAR CONVOLUTION PROPERTY ===\n");
g = [1, 2, 1, -1]; h = [0, 1/3, -1/3, 1/3];
disp(clean(circconv_direct(g, h)), "Test 1 direct = ");
disp(clean(circconv_fft(g, h)),    "Test 1 fft    = ");
rand("seed", 1);
for N = [8, 16, 64, 256]
    x = rand(1, N, "normal"); v = rand(1, N, "normal");
    e = max(abs(circconv_direct(x, v) - circconv_fft(x, v)));
    mprintf("N = %3d : max|y_direct - y_fft| = %.3e\n", N, e);
end
// Plot one random test (N = 16)
N = 16; x = rand(1, N); v = rand(1, N); n = 0:N-1;
y1 = circconv_direct(x, v); y2 = circconv_fft(x, v);
scf(6); clf();
h1 = stem_plot(n, y1, "blue");
plot(n, y2, "ro"); h2 = gce(); h2 = h2.children; h2.mark_size = 8;
xtitle("Circular convolution (N = 16): direct vs FFT", "n", "y(n)");
legend([h1, h2], ["direct"; "FFT-based"], 4);
a = gca(); a.data_bounds(1, :) = [-0.5, 0];
xgrid(color("gray"));
//-------------------------------------------------------

//-------------------------------------------------------
// Exercise 7: linear convolution using the FFT (zero-padding)
function y = linconv_fft(x, h)
    L = length(x); M = length(h);
    Ny = L + M - 1;                    // length of linear convolution
    Nfft = 2^nextpow2(Ny);             // any Nfft >= Ny works; 2^p is fastest
    xp = [matrix(x, 1, L), zeros(1, Nfft - L)];
    hp = [matrix(h, 1, M), zeros(1, Nfft - M)];
    y = ifft(fft(xp) .* fft(hp));
    y = y(1:Ny);                       // keep the Ny valid samples
    if isreal(x) & isreal(h) then
        y = real(y);
    end
endfunction

// Testcases
mprintf("=== EXERCISE 7: LINEAR CONVOLUTION VIA FFT ===\n");
x = [1, 2, 3]; h = [1, -1, 2, 0, 5];
disp(clean(linconv_fft(x, h)), "linconv_fft(x,h) = ");
disp(conv(x, h),               "conv(x,h)        = ");
rand("seed", 2);
for LM = [10 4; 50 17; 126 126; 1000 333]'
    x = rand(1, LM(1), "normal"); h = rand(1, LM(2), "normal");
    e = max(abs(linconv_fft(x, h) - conv(x, h)));
    mprintf("L = %4d, M = %3d : max|error| = %.3e\n", LM(1), LM(2), e);
end
// Plot test L = 20, M = 8
x = rand(1, 20); h = ones(1, 8)/8;
y1 = conv(x, h); y2 = linconv_fft(x, h); n = 0:length(y1)-1;
scf(7); clf();
h1 = stem_plot(n, y1, "blue");
plot(n, y2, "ro"); h2 = gce(); h2 = h2.children; h2.mark_size = 8;
xtitle("Linear convolution (L = 20, M = 8): conv vs linconv_fft", "n", "y(n)");
legend([h1, h2], ["conv"; "linconv_fft"], 1);
a = gca(); a.data_bounds(1, :) = [-0.5, 0];
xgrid(color("gray"));
//-------------------------------------------------------

//-------------------------------------------------------
// Exercise 8: four methods for the linear convolution of x and g
mprintf("=== EXERCISE 8: FOUR METHODS ===\n");
rand("seed", 3);
x = rand(1, 126);
g = rand(1, 126);
// METHOD 1
y1 = conv(x, g);
// METHOD 2
X = fft([x zeros(1,120)]); G = fft([g zeros(1,120)]);
y2 = real(ifft(X .* G));
// METHOD 3
X = fft([x zeros(1,125)]); G = fft([g zeros(1,125)]);
y3 = real(ifft(X .* G));
// METHOD 4
X = fft([x zeros(1,130)]); G = fft([g zeros(1,130)]);
y4 = real(ifft(X .* G));

mprintf("length: y1 = %d, y2 = %d, y3 = %d, y4 = %d\n", ..
        length(y1), length(y2), length(y3), length(y4));
e2 = abs(y2 - y1(1:246));
e3 = abs(y3 - y1);
e4 = abs(y4(1:251) - y1);
mprintf("Method 2: max error = %.3e (missing samples 247..251)\n", max(e2));
mprintf("Method 3: max error = %.3e\n", max(e3));
mprintf("Method 4: max error = %.3e, max|y4(252:256)| = %.3e\n", ..
        max(e4), max(abs(y4(252:256))));
// time aliasing check: y2(n) = y(n) + y(n+246), n = 0..4
mprintf("Method 2 aliasing check: max|y2(0:4)-(y(0:4)+y(246:250))| = %.3e\n", ..
        max(abs(y2(1:5) - (y1(1:5) + y1(247:251)))));

// Average execution time over R runs
R = 2000; t = zeros(1, 4);
tic(); for r = 1:R, y = conv(x, g); end; t(1) = toc()/R;
tic(); for r = 1:R, y = ifft(fft([x zeros(1,120)]).*fft([g zeros(1,120)])); end; t(2) = toc()/R;
tic(); for r = 1:R, y = ifft(fft([x zeros(1,125)]).*fft([g zeros(1,125)])); end; t(3) = toc()/R;
tic(); for r = 1:R, y = ifft(fft([x zeros(1,130)]).*fft([g zeros(1,130)])); end; t(4) = toc()/R;
for m = 1:4
    mprintf("Method %d: average time = %7.2f us\n", m, 1e6*t(m));
end

// Same comparison for longer signals (L = 4096): conv vs Method-4 style FFT
xl = rand(1, 4096); gl = rand(1, 4096); R = 20;
tic(); for r = 1:R, y = conv(xl, gl); end; tc = toc()/R;
tic(); for r = 1:R, y = ifft(fft([xl zeros(1,4096)]).*fft([gl zeros(1,4096)])); end; tf = toc()/R;
mprintf("L = 4096: conv = %.2f ms, FFT (N = 8192) = %.2f ms\n", 1e3*tc, 1e3*tf);

scf(8); clf();
// (a) zoom on the first 15 samples: time aliasing of Method 2
n = 0:14;
subplot(2,1,1);
h1 = stem_plot(n, y1(1:15), "blue");
plot(n, y2(1:15), "ro"); h2 = gce(); h2 = h2.children; h2.mark_size = 8;
xtitle("First 15 samples: Method 1 (conv) vs Method 2 (N = 246)", "n", "y(n)");
legend([h1, h2], ["Method 1: conv"; "Method 2: N = 246"], 4);
a = gca(); a.data_bounds(1, :) = [-0.5, 0]; xgrid(color("gray"));
// (b) absolute error on a log scale (zeros clipped to 1e-17)
subplot(2,1,2);
n = 0:250;
plot2d(0:245, max(e2, 1e-17), style = color("red"),     logflag = "nl");
plot2d(n,     max(e3, 1e-17), style = color("green"),   logflag = "nl");
plot2d(n,     max(e4, 1e-17), style = color("magenta"), logflag = "nl");
xtitle("Absolute error with respect to conv (log scale)", "n", "|error|");
legend(["Method 2"; "Method 3"; "Method 4"], 1);
xgrid(color("gray"));
//-------------------------------------------------------


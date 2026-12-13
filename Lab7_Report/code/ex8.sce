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

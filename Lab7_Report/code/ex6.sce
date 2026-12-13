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

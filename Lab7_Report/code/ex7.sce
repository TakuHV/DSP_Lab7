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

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

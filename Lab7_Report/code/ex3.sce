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

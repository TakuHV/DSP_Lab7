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

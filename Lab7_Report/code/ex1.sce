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

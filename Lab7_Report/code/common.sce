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

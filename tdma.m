function x = tdma(a, b, c, d)
%TDMA  Solve a tridiagonal system with the Thomas algorithm.
%   a: lower diagonal, a(i) multiplies x(i-1), a(1) is not used
%   b: main diagonal
%   c: upper diagonal, c(i) multiplies x(i+1), c(n) is not used
%   d: right-hand side

n = numel(d);

% Forward elimination, including the last row
for i = 2:n
    m = a(i) / b(i-1);
    b(i) = b(i) - m * c(i-1);
    d(i) = d(i) - m * d(i-1);
end

% Back substitution
x = zeros(n, 1);
x(n) = d(n) / b(n);
for i = n-1:-1:1
    x(i) = (d(i) - c(i) * x(i+1)) / b(i);
end
end

function c = fit_circle_center(z)
% FIT_CIRCLE_CENTER Least-squares (Kasa) circle fit to complex IQ samples.
%
% A chest echo exp(j*phi(t)) traces a circle in the I/Q plane. Static
% clutter and DC leakage do not change the circle's shape - they only
% move its centre away from the origin. Estimating that centre and
% subtracting it recovers the moving echo before phase demodulation.
%
% Input:
%   z - complex IQ samples (vector)
% Output:
%   c - estimated circle centre (complex scalar)

x = real(z(:));
y = imag(z(:));

A = [2*x, 2*y, ones(size(x))];
b = x.^2 + y.^2;
p = A \ b;

c = p(1) + 1j*p(2);

end

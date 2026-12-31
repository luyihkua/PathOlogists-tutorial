function R = po_rand(seed)
%PO_RAND  Own stream of uniform random numbers: R(m,n) returns an m-by-n matrix.
%   Mersenne Twister, the same numbers as numpy.random.RandomState(seed); seed 0
%   is 5489 in MATLAB.  The global stream (RNG) is not touched, so workers can
%   draw independently.
    if seed == 0
        seed = 5489;
    end
    s = RandStream('mt19937ar', 'Seed',seed);
    R = @(m,n) rand(s, m, n);
end

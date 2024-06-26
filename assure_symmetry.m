function sym_A = assure_symmetry(A)
    [m,n] = size(A);
    assert(m == n);
    sym_A = (A + A')/2;
end

function assert_equal(A,B)
    disp("diff of asserted equal values")
    disp(A-B)
    assert(sum(sum(abs(A - B))) < numel(A) * 1e-6)
end

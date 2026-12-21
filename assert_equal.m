% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function assert_equal(A,B)
    disp("diff of asserted equal values")
    disp(A-B)
    assert(sum(sum(abs(A - B))) < numel(A) * 1e-6)
end

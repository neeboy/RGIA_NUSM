% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function sym_A = assure_symmetry(A)
    [m,n] = size(A);
    assert(m == n);
    sym_A = (A + A')/2;
end

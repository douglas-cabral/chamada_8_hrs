function v_tilde = skew(v)
% Skew-symmetric matrix representing the first element of the cross product

v_tilde = [
    0 -v(3) v(2)
    v(3) 0 -v(1)
    -v(2) v(1) 0
    ];
function R_align = localRotationMatrix(target_vec)
%LOCALROTATIONMATRIX Returns rotation matrix to align local +Z to target_vec
%   R_align * [0;0;1] = unit(target_vec)
%
%   target_vec : 1x3 or 3x1 vector pointing outward from origin to sphere surface

target_vec = target_vec(:) / norm(target_vec);   % normalize
z_local = [0; 0; 1];

% If already aligned (or opposite), handle separately
if abs(dot(z_local, target_vec)) > 0.9999
    if dot(z_local, target_vec) > 0
        R_align = eye(3);
    else
        % flip 180° about X (or any perpendicular axis)
        R_align = [1 0 0; 0 -1 0; 0 0 -1];
    end
    return
end

% --- Rodrigues' rotation formula ---
v = cross(z_local, target_vec);
s = norm(v);
c = dot(z_local, target_vec);
vx = [   0   -v(3)  v(2);
        v(3)   0   -v(1);
       -v(2)  v(1)   0 ];

R_align = eye(3) + vx + vx^2 * ((1 - c) / s^2);
end

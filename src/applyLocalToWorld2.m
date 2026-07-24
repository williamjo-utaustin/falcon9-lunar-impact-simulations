function [world_pts, r_norm_rot] = applyLocalToWorld2(local_pts, R_align, r_target, phi, psi)
%APPLYLOCALTOWORLD Rotate (with optional spin) and translate local coords.
%
%   world_pts = applyLocalToWorld(local_pts, R_align, r_target)
%   world_pts = applyLocalToWorld(local_pts, R_align, r_target, phi, psi)
%
%   Applies a composite transform:
%       1) Optional local spin: R_local = Rz(phi) * Ry(psi)
%       2) Alignment rotation: R_align (local → world)
%       3) Translation by r_target
%
%   Inputs:
%     local_pts : [N×3] array of points in local coordinates
%     R_align   : [3×3] rotation matrix aligning +Z with target direction
%     r_target  : [1×3] translation vector (world-space origin)
%     phi       : (optional) azimuthal spin angle [radians]
%     psi       : (optional) polar tilt angle [radians]
%
%   Output:
%     world_pts : [N×3] array of transformed coordinates in world frame
%
%   Example:
%     R_align = localRotationMatrix([1 -1 1]);
%     pts_local = [x(:), y(:), z(:)];
%     world_pts = applyLocalToWorld(pts_local, R_align, [3 -1 0.5], deg2rad(10), deg2rad(15));
%
%   Notes:
%     - If phi/psi are omitted, only alignment and translation are applied.
%     - Rotations follow right-hand rule, applied column-wise (Z first, Y next).
%     - Works for any local geometry (ring, mesh, patch, etc.).

    arguments
        local_pts (:,3) double
        R_align   (3,3) double
        r_target  (1,3) double
        phi       (1,1) double = 0
        psi       (1,1) double = 0
    end

    % ---------------------------------------------------------------
    % 1) Construct optional local spin rotation (Z then Y)
    % ---------------------------------------------------------------
    if phi ~= 0 || psi ~= 0
        Rz = [cos(phi) -sin(phi) 0;
              sin(phi)  cos(phi) 0;
              0         0        1];
        Ry = [cos(psi) 0 sin(psi);
              0        1 0;
             -sin(psi) 0 cos(psi)];
        R_local_spin = Rz * Ry;
    else
        R_local_spin = eye(3);
    end

    % ---------------------------------------------------------------
    % 2) Combine spin + alignment into total world rotation
    % ---------------------------------------------------------------
    R_total = R_align * R_local_spin;

    % ---------------------------------------------------------------
    % 3) Apply total rotation and translation
    % ---------------------------------------------------------------
    world_pts = (R_total * local_pts.').';     % rotate each point
    world_pts = world_pts + r_target;          % translate to world origin

    % --- Return rotated local +Z axis ---
    r_norm_rot = R_total * [0;0;1];
end

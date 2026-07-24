function sunLon_rad = sun_longitude(time_sec, dpstfl)
%SUN_LONGITUDE  Solar selenographic longitude (radians), wrapped to (-pi, pi]
% Matches the Fortran routine you shared:
%   th_r = -((time/86400)+dpstfl)*(360/29.53)
%   wrap to (-180,180], then convert to radians.
%
% Inputs
%   time_sec : seconds past midnight (scalar)
%   dpstfl   : phase-like offset (days), from your main code
%
% Output
%   sunLon_rad : radians in (-pi, pi]

    % --- replicate Fortran arithmetic ---
    th_r = -((time_sec/86400) + dpstfl) * (360/29.53);   % degrees, can be any real

    % Fortran wrap: (-180, 180]
    if th_r <= 180
        sunLon_deg = th_r;
        if th_r < -180
            sunLon_deg = th_r + 360;
        end
    else
        sunLon_deg = th_r - 360;
    end

    % Convert to radians (Fortran used 0.01745329 ~ pi/180)
    sunLon_rad = sunLon_deg * (pi/180);
end

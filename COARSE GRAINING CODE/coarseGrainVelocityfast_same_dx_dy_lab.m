function [Vx_grid_lab, Vy_grid_lab] = coarseGrainVelocityfast_same_dx_dy_lab(x_wrt_intrud, y_wrt_intrud, vx_wrt_intrud, vy_wrt_intrud, dia, X ,Y, sigma);


[Ny, Nx] = size(X);
Vx_grid_lab = zeros(Ny, Nx);
Vy_grid_lab = zeros(Ny, Nx);
Np = length(x_wrt_intrud);


for i = 1:Ny
    for j = 1:Nx

        w_sum = 0;
        vx_sum = 0;
        vy_sum = 0;

        for p = 1:Np
            dxp = X(i,j) - x_wrt_intrud(p);
            dyp = Y(i,j) - y_wrt_intrud(p);
            r2 = dxp^2 + dyp^2;

            w = (1/(2*pi*sigma^2)) * exp(-r2/(2*sigma^2));

            vx_sum = vx_sum + vx_wrt_intrud(p)*w;
            vy_sum = vy_sum + vy_wrt_intrud(p)*w;
            w_sum = w_sum + w;


        end
        if (w_sum > 1e-10)
            Vx_grid_lab(i,j) = vx_sum / w_sum;
            Vy_grid_lab(i,j) = vy_sum / w_sum;


        end
    end
end
end
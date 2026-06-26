clear; clc; close all;

%% 1. Locate and Open Structural Geometry
mesh_file = 'mesh_config.txt';
if ~exist(mesh_file, 'file')
    error('CRITICAL: Cannot find %s!', mesh_file);
end

mesh_data = fopen(mesh_file, 'r');
counts = fscanf(mesh_data, '%d %d', 2);
num_nodes = counts(1);
num_elements = counts(2);

nodes = fscanf(mesh_data, '%f %f', [2, num_nodes])';
elements = fscanf(mesh_data, '%d %d %d', [3, num_elements])';
elements = elements + 1; 
fclose(mesh_data);

%% 2. Setup Animation Viewport
figure('Color', [1 1 1], 'Position', [200, 200, 700, 550]);
total_steps = 1000; % Matches the 1000 implicit steps from C++

fprintf('Engine ready. Executing smooth 10-second playback sequence...\n');

%% 3. Playback Loop (Stepping by 5 for perfectly paced visualization)
for step = 5:5:total_steps
    filename = sprintf('heat_step_%d.txt', step);
    
    if exist(filename, 'file')
        temp_data = fopen(filename, 'r');
        temperatures = fscanf(temp_data, '%f', [1, num_nodes])';
        fclose(temp_data);
        
        % Render the thermal heatmap
        trisurf(elements, nodes(:,1), nodes(:,2), zeros(num_nodes,1), temperatures, 'EdgeColor', 'none');
        
        % Viewport Styles
        view(2);            
        shading interp;     
        colormap(jet);      
        colorbar;           
        clim([20 100]);     
        
        % Accurate time calculation matching our dt = 0.01s
        title(sprintf('2D FEM Implicit Heat Diffusion\\newlineTime: %.2f / 10.00 seconds', step * 0.01), 'FontSize', 12);
        xlabel('X Coordinate (meters)');
        ylabel('Y Coordinate (meters)');
        axis equal;
        grid on;
        
        drawnow;            
        pause(0.03);        % Tightly timed delay for a beautiful, steady movie pace
    end
end
fprintf('Playback complete.\n');
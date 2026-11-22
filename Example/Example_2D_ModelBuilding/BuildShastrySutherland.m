% Orthogonal dimers on a 4-by-4 torus. Keep the Hamiltonian in MPO form.
repo = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(repo,'SpinModel'), fullfile(repo,'SpinModel','IntrcMap_Folder'), ...
    fullfile(repo,'ManyBodySolver','TensorFunction'));

[geo, model] = SpinModel_SLSS();
geo.Lx = 4;
geo.Ly = 4;
geo.BCX = 'PBC';
geo.BCY = 'PBC';
geo.L = geo.Lx * geo.Ly;
Para = struct('Geo',geo, 'L',geo.L, 'd',2, 'IntrcMap_Name',model.IntrcMap);
Para.Model = struct('J',0.6, 'JD',1.0);

[~, edges, dimers] = IntrcMap_SLSS(Para);
Hmpo = AutomataInit(Para);
fprintf('SS torus: %d square edges and %d diagonal dimers\n', size(edges,1), size(dimers,1));
disp(dimers);  % site IDs use (x-1)*Ly+y; the double-seam dimer is [4 13]

% Six-site honeycomb hexagon. Each gamma bond has J Si.Sj + Kgamma Si^gamma Sj^gamma.
% With z vertical, the perimeter 2-4-6-5-3-1-2 has bond types x-y-z-x-y-z.
repo = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(repo,'SpinModel'), fullfile(repo,'SpinModel','IntrcMap_Folder'), ...
    fullfile(repo,'ManyBodySolver','TensorFunction'));

[geo, model] = SpinModel_KitaevHei();
geo.Lx = 3;
geo.Ly = 2;
geo.L = geo.Lx * geo.Ly;
Para = struct('Geo',geo, 'L',geo.L, 'd',2, 'IntrcMap_Name',model.IntrcMap);
Para.Model = struct('J',0.25, 'Kx',1.0, 'Ky',-0.7, 'Kz',0.45);

bonds = Bond_Info_Kitaev(Para);  % columns: first site, second site, bond type
Hmpo = AutomataInit(Para);
Hdense = MPO2H(Hmpo.A);
fprintf('Honeycomb hexagon: %d bonds, ground-state energy %.8f\n', size(bonds,1), min(eig(Hdense)));

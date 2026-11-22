function Intr = IntrcMap_KitaevHei(Para)
% Each gamma bond carries J Si.Sj + Kgamma Si^gamma Sj^gamma.
bonds = Bond_Info_Kitaev(Para);
model = Para.Model;
J = 0;
if isfield(model, 'J')
    J = model.J;
end
K = zeros(1, 3);
if isfield(model, 'K')
    K(:) = model.K;  % isotropic shorthand used by older direct callers
end
names = {'Kx', 'Ky', 'Kz'};
for a = 1:3
    if isfield(model, names{a})
        K(a) = model.(names{a});
    end
end

sites = cell2mat(bonds(:,1:2));
exchange = repmat(J, size(sites,1), 3);
types = {'x-type', 'y-type', 'z-type'};
for a = 1:3
    rows = strcmp(bonds(:,3), types{a});
    exchange(rows,a) = J + K(a);
end
Intr = DiagonalExchangeMap(Para.d, sites, exchange);
end

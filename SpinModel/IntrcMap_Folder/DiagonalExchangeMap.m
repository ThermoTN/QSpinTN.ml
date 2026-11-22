function Intr = DiagonalExchangeMap(d, sites, exchange)
% exchange(b,:) contains the physical xx, yy and zz coefficients on bond b.
[Sx, Sy, Sz] = SpinOp(d);
ops = {Sx, imag(Sy), Sz};
mpoSign = [1, -1, 1];  % Sy x Sy = -imag(Sy) x imag(Sy)
names = {'Sx', 'Sy', 'Sz'};
sites = sort(sites,2);
active = exchange ~= 0;
if ~any(active(:))
    active(:) = true;  % the legacy ED reader needs a bond list even at zero exchange
end
[axis, bond] = find(active.');
% Named endpoints and physical CS are also used by the legacy ED reader.
term = struct('site', [], 'operator', {{}}, 'J', [], 'JmpOut', [], ...
    'JmpIn', [], 'JmpOut_type', '', 'JmpIn_type', '', 'CS', []);
Intr = repmat(term, numel(bond), 1);
for n = 1:numel(bond)
    b = bond(n);
    a = axis(n);
    value = exchange(b,a);
    Intr(n).site = sites(b,:);
    Intr(n).operator = {ops{a}, ops{a}};
    Intr(n).J = mpoSign(a)*value;
    Intr(n).JmpOut = sites(b,1);
    Intr(n).JmpIn = sites(b,2);
    Intr(n).JmpOut_type = names{a};
    Intr(n).JmpIn_type = names{a};
    Intr(n).CS = value;
end
end

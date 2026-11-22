function Intr = IntrcMap_SquareDM(Para)
% For the physical arrow i -> j, exchange(a,b) multiplies S_i^a S_j^b.
[Sx, Sy, Sz] = SpinOp(Para.d);
spin = {Sx, Sy, Sz};
J = Para.Model.J;
Intr = struct('site',{}, 'operator',{}, 'J',{});
for e = 1:size(Para.Model.bonds,1)
    D = Para.Model.D(e,:);
    exchange = [    J,  D(3), -D(2); ...
                -D(3),     J,  D(1); ...
                 D(2), -D(1),     J];
    [sites, order] = sort(Para.Model.bonds(e,:));
    [left, right] = find(exchange);
    for k = 1:numel(left)
        a = left(k);
        b = right(k);
        ops = spin([a,b]);
        Intr(end+1).site = sites;
        Intr(end).operator = ops(order);
        Intr(end).J = exchange(a,b);
    end
end
end

function [Q, D, sensors] = make_Q_and_D(m,q)
Q = zeros(m, 2);
D = zeros(m, 2);

sensors = zeros(q*4, 2);
spacing = ((1:q).' - 0.5) / q;

sensors(1:q, 1) = spacing; 
sensors(q+1:2*q, :) = [ones(q, 1), spacing]; 
sensors(2*q+1:3*q, :) = [spacing, ones(q, 1)];
sensors(3*q+1:4*q, 2) = spacing;

row = 1;

for edge_i = 1:3
    for i = 1:q
        index_i = (edge_i - 1)*q + i;
        for edge_j = (edge_i + 1):4
            for j = 1:q
                index_j = (edge_j - 1)*q + j;
                
                Q(row, :) = sensors(index_i, :);
                D(row, :) = sensors(index_j, :);
                row = row + 1;
            end
        end
    end
end
end
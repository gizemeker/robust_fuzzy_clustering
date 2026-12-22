function [new_centers_out, obj_func_out, U_new, T_new] = ipfcm(data, U, center, C, bandwith, theta, expo, eta,b)
% This function is implemented by Eker et. al. based on Saberi et. al.'s
% IPFCM paper. See readme for details. 
% To implement IPFCM-NC, supply center, U, b from pfcm noise outputs.

transposed_V= center';
transposed_data = data.';
N=length(transposed_data(1,:));
D=length(transposed_data(:,1));
% Find covariance norm matrix A
    
tempmean=0; % calculate mean
for j=1:N
    tempmean=tempmean + transposed_data(:,j);
end
mean=tempmean/N;

% calculate covariance 
cov = 0;
for j = 1:N
    cov = cov + (transposed_data(:,j) - mean) * (transposed_data(:,j) - mean)';
end

cov = cov/N;
A = inv(cov);

new_centers = cell(C,1);
obj_func_per = cell(C,1);

maxU = max(U);
index = cell(C,1);

for i=1:C
    index{i} = find(U(i,:) == maxU);
    mu{i} = sum(data(index{i},:))/size(data,1) ;
    sigma{i} =  distfcm(data(index{i},:),mu{i}) ;
    size_sumParts = size(transposed_V); 
    for k=1:1000
        sum_parts = zeros(size_sumParts(1),1);
    for j=1:N     
        % Move the cluster centers
        diff_to_center = transposed_data(:,j)-transposed_V(:,i);
        sigma_i = (bandwith*min(sigma{i}))*(bandwith*min(sigma{i}));
        part_1 = diff_to_center/sigma_i ;
        part_2 = exp(-diff_to_center'*A*diff_to_center/sigma_i);
        sum_parts =  sum_parts + (part_1 .* part_2);        
    end   
    new_centers{i} = transposed_V(:,i) + (theta .* sum_parts);
    % using chebyshev distance L-infinity norm
    obj_func_per{k} = max(abs(transposed_V(:,i) - new_centers{i}))/max(abs(new_centers{i})); 
    if obj_func_per{k} < 0.0001, break ; end
    transposed_V(:,i) = transposed_V(:,i) + (theta .* sum_parts);
    end
end
new_centers_out = cell2mat(new_centers.');
obj_func_out = vertcat(obj_func_per{:});

% transpose so that it can fit into the matrix of obj func results in the
% next step

V = new_centers_out;

K=1;
for i=1:C
    sumU=0;
    for j=1:N
        sumU=sumU+((U(i,j))^expo);
    end
    sumG=0;
    for j=1:N
        sumG=sumG+(U(i,j)^expo)*((transposed_data(:,j)-V(:,i))'*A*(transposed_data(:,j)-V(:,i)));
    end
    gamma(i)=K*sumG/sumU;
end

%     Re-calculating typicality matrix,T.
    
for i=1:C
    for j=1:N
        dji=(transposed_data(:,j)-V(:,i))'*A*(transposed_data(:,j)-V(:,i));
        T_new(i,j)=(1+(((b/gamma(i))*dji)^(1/(eta-1))))^(-1);
    end
end


    for i=1:C
        for j=1:N
            dji=(transposed_data(:,j)-V(:,i))'*A*(transposed_data(:,j)-V(:,i));
            for k=1:C
                djk=(transposed_data(:,j)-V(:,k))'*A*(transposed_data(:,j)-V(:,k));
                mf(k)=(dji/djk)^(1/(expo-1));
            end
            sumU=0;
            for k=1:C
                sumU=sumU+mf(k);
            end
            U_new(i,j)=1/sumU;
        end
    end

end

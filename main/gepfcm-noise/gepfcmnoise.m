function [U, V, T, S, R, Eo] = gepfcmnoise(data,cluster_n, a, b, delta, ruopt)
% initialised with fkm noise
%   DATA: matrix of data to be clustered. (Each row is a data point.)
%   U: partition matrix. (U(i,j) is the MF value of data j in cluster j.)
%   CLUSTER_N: number of clusters.
%   EXPO: exponent (> 1) for the partition matrix.
%   U_NEW: new partition matrix.
%   CENTER: center of clusters. (Each row is a center.)
%   A: Covariance norm matrix
%   R: Radius of the hyperellipsoid 
%   ERR: objective function for partition U.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%% Constants %%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% N = length(data(1,:));
% D = length(data(:,1));
e = 0.00001;
%a = 1 ;%cFCM=1;;
%b = 1 ;%cPCM=1;
c1E = 1;
c2E = 1;
eta = 2; 
expo = 2; % replace m with expo
%C=2; %center
KF = 1;
%ruopt=25; %calculate this!
Ti = 1000; % iter = 1000; (iter?)
% taken from Askari
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% c = size(U,1); % grab the numbr of centers from previous output.
% [n,r] = size(data); % find the dimension of data.
% mf = U.^expo;       % MF matrix after exponential modification
% center = mf*data./(sum(mf,2)*ones(1,size(data,2))); %new center
% 
% dist = distfcm(center, data);   % fill the distance matrix



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% insert PFCM here (that initialises with FCM noise)

[U, T_pfcm, V_pfcm, gamma] = noise_pfcm(data, cluster_n,  a,b, delta);
C = size(U,1);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
T = T_pfcm ;
V= V_pfcm.';
data = data.';

N=length(data(1,:));
D=length(data(:,1));
% Find covariance norm matrix A

tempmean=0; % calculate mean
for j=1:N
    tempmean=tempmean + data(:,j);
end
mean=tempmean/N ;

% calculate covariance 
cov = 0;
for j = 1:N
    cov = cov + (data(:,j) - mean) * (data(:,j) - mean)';
end

% calculate covariance norm matrix A
% Askari says dont use covariance norm if there are outliers? investigate
cov = cov/N ;

A = inv(cov) ;

% GEPFCM algorithm

for iR=1:KF
    
%     Determination of radii of the clusters based on PCNM.
    
    for i=1:C
        for j=1:N
            dji=(data(:,j)-V(:,i))'*A*(data(:,j)-V(:,i));
            % typicality
            Tf(i,j)=(1+(((b/gamma(i))*dji)^(1/(eta-1))))^(-1);
        end
    end
    
    for i=1:C
        sum1=0;
        sum2=0;
        for j=1:N
            sum1=sum1+(Tf(i,j)^eta)*(data(:,j)-V(:,i))*(data(:,j)-V(:,i))';
            sum2=sum2+(Tf(i,j)^eta);
        end
        PCNM=inv(sum1/sum2);
        sum1=0;
        sum2=0;
        for j=1:N
            sum1=sum1+(Tf(i,j)^eta)*(data(:,j)-V(:,i))'*A*(data(:,j)-V(:,i));
            sum2=sum2+(Tf(i,j)^eta);
        end
        R(i)=sqrt(sum1/sum2);
        omega(i)=ruopt/(R(i)^2);
    end
    
    Norm(1)=0;
    for j=1:N
        for i=1:C
            Norm(1)=Norm(1)+U(i,j)^2;
        end
    end
    Norm(1)=sqrt(Norm(1));



%     Calculating gama
    
    for j=1:length(data(1,:))
        Xj=data(:,j);
        for i=1:C
            dji=(Xj-V(:,i))'*A*(Xj-V(:,i));
            for k=1:C
                djk=(Xj-V(:,k))'*A*(Xj-V(:,k));
                mf(k)=(dji/djk)^(1/(expo-1));
            end
            sumU=0;
            for k=1:C
                sumU=sumU+mf(k);
            end
            Uf(i,j)=1/sumU;
        end
    end
    
    for i=1:C
        sumU=0;
        for j=1:N
            sumU=sumU+((Uf(i,j))^expo);
        end
        sumG=0;
        for j=1:N
            sumG=sumG+(Uf(i,j)^expo)*((data(:,j)-V(:,i))'*A*(data(:,j)-V(:,i)));
        end
        gama(i)=cluster_n*sumG/sumU;
    end
    
%     Controlling entropy term for switching between algorithms.
    
    if c1E~=0
        for i=1:C
            c1Ei(i)=omega(i);
        end
    else
        for i=1:C
            c1Ei(i)=0;
        end
    end
    
    for t=2:Ti %iteration number 

    %     Calculating S matrix.
    
    for i=1:C
        for j=1:N
            dji=(data(:,j)-V(:,i))'*A*(data(:,j)-V(:,i));
            S(i,j)=exp(-1-(c1Ei(i)/c2E)*f1E(dji));
        end
    end
    
    %     Cluster centers.
    
    for i=1:C
        sumV=0;
        for j=1:N
            dji=(data(:,j)-V(:,i))'*A*(data(:,j)-V(:,i));
            sumV=sumV+((a*(U(i,j))^expo)*fFCMp(omega(i),dji)+(b*(T(i,j))^eta)*f1PCMp(omega(i),dji)+gama(i)*((1-T(i,j))^eta)*f2PCMp(omega(i),dji)+c1Ei(i)*S(i,j)*f1Ep(dji))*data(:,j);
        end
        sumUTS=0;
        for j=1:N
            dji=(data(:,j)-V(:,i))'*A*(data(:,j)-V(:,i));
            sumUTS=sumUTS+(a*(U(i,j))^expo)*fFCMp(omega(i),dji)+(b*(T(i,j))^eta)*f1PCMp(omega(i),dji)+gama(i)*((1-T(i,j))^eta)*f2PCMp(omega(i),dji)+c1Ei(i)*S(i,j)*f1Ep(dji);
        end
        V0=sumV/sumUTS;
        for j0=1:D
            V(j0,i)=V0(j0);
        end
    end
    
    %     Calculating U matrix.
    
    for i=1:C
        for j=1:N
            dji=(data(:,j)-V(:,i))'*A*(data(:,j)-V(:,i));
            for k=1:C
                djk=(data(:,j)-V(:,k))'*A*(data(:,j)-V(:,k));
                mf(k)=(fFCM(omega(i),dji)/fFCM(omega(i),djk))^(1/(expo-1));
            end
            sumU=0;
            for k=1:C
                sumU=sumU+mf(k);
            end
            U(i,j)=1/sumU;
        end
    end
    
%     Calculating T matrix.
    
    for i=1:C
        for j=1:N
            dji=(data(:,j)-V(:,i))'*A*(data(:,j)-V(:,i));
            T(i,j)=(1+(((b/gama(i))*(f1PCM(omega(i),dji)/f2PCM(omega(i),dji)))^(1/(eta-1))))^(-1);
        end
    end

%     Checking convergence
    
    Norm(t)=0;
    for j=1:N
        for i=1:C
            Norm(t)=Norm(t)+U(i,j)^2;
        end
    end
    Norm(t)=sqrt(Norm(t));
    E0(t-1)=abs(Norm(t)-Norm(t-1));
    Eo=E0(t-1);
    %t;
    %Eo;
    %fprintf('Iteration count = %d, obj. = %d\n', t,Eo);
    if E0(t-1)<e;
        break
    else
    end
    end

% obj_fcn = 0;
% obj_fcn1 = 0;
% obj_fcn3 = 0;
% for i = 1:c
%     obj_fcn2 = 0;
%     for k = 1:n
%         obj_fcn1 = obj_fcn1 + a*(U(i,k)^expo)*tmp(i,k);
%         obj_fcn2 = obj_fcn2 + (1-U(i,k))^expo;
%     end
%     obj_fcn3 = obj_fcn3 + eta(i)*obj_fcn2;
% end
% obj_fcn = obj_fcn1 + obj_fcn3;
% 
end


% plot(data(1,:),data(2,:),'bo')
% hold on
% plot(V(1,:),V(2,:),'r*')





% end of function



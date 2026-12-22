function [U, T, V, gamma, Eo] = pfcm(data, C, a, b)
% PFCM is adapted from GEPFCM, code provided by Askari et. al. 
yd=data';
N=length(yd(1,:));
D=length(yd(:,1));
e=0.00001;
cFCM=a;
cPCM=b;
eta=2;
m=2;
Ti=1000;

% FCM algorithm
% Using results of the FCM, initial cluster centers (prototypes),
% intial partition matrix and values of gamma for PFCM are obtained.
% Applying PFCM, new U,V and gamma matrices are obtained by which
% GPFCM algorithm is initialized.

% Calculating covariance norm matrix, A.

sumYD=0;
for j=1:N
    sumYD=sumYD+yd(:,j);
end
YDave=sumYD/N;
Cov=0;
for j=1:N
    Cov=Cov+(yd(:,j)-YDave)*(yd(:,j)-YDave)';
end
Cov=Cov/N;
A=inv(Cov);

% FCM.
rng(10);
U=rand(C,N);
% load U
Norm(1)=0;
for j=1:N
    for i=1:C
        Norm(1)=Norm(1)+U(i,j)^2;
    end
end
Norm(1)=sqrt(Norm(1));

for t=2:Ti
    
%     Cluster centers

    for i=1:C
        sumV=0;
        sumU=0;
        for j=1:N
            sumV=sumV+((U(i,j))^m)*yd(:,j);
            sumU=sumU+((U(i,j))^m);
        end
        V0=sumV/sumU;
        for j0=1:D
            V(j0,i)=V0(j0);
        end
    end
    
%     Calculating partition matrix.
    
    for i=1:C
        for j=1:N
            dji=(yd(:,j)-V(:,i))'*A*(yd(:,j)-V(:,i));
            for k=1:C
                djk=(yd(:,j)-V(:,k))'*A*(yd(:,j)-V(:,k));
                mf(k)=(dji/djk)^(1/(m-1));
            end
            sumU=0;
            for k=1:C
                sumU=sumU+mf(k);
            end
            U(i,j)=1/sumU;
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
    if E0(t-1)<e
        break
    else
    end
end

% PFCM algorithm

% Calculating gamma

K=1;
for i=1:C
    sumU=0;
    for j=1:N
        sumU=sumU+((U(i,j))^m);
    end
    sumG=0;
    for j=1:N
        sumG=sumG+(U(i,j)^m)*((yd(:,j)-V(:,i))'*A*(yd(:,j)-V(:,i)));
    end
    gamma(i)=K*sumG/sumU;
end

Norm(1)=0;
for j=1:N
    for i=1:C
        Norm(1)=Norm(1)+U(i,j)^2;
    end
end
Norm(1)=sqrt(Norm(1));

for t=2:Ti
    
    %     Calculating typicality matrix,T.
    
    for i=1:C
        for j=1:N
            dji=(yd(:,j)-V(:,i))'*A*(yd(:,j)-V(:,i));
            T(i,j)=(1+(((cPCM/gamma(i))*dji)^(1/(eta-1))))^(-1);
        end
    end
    
%     Cluster centers

    for i=1:C
        sumV=0;
        sumUT=0;
        for j=1:N
            sumV=sumV+((cFCM*(U(i,j))^m)+(cPCM*(T(i,j))^eta))*yd(:,j);
            sumUT=sumUT+((cFCM*(U(i,j))^m)+(cPCM*(T(i,j))^eta));
        end
        V0=sumV/sumUT;
        for j0=1:D
            V(j0,i)=V0(j0);
        end
    end

%     Calculating partition matrix,U.
    
    for i=1:C
        for j=1:N
            dji=(yd(:,j)-V(:,i))'*A*(yd(:,j)-V(:,i));
            for k=1:C
                djk=(yd(:,j)-V(:,k))'*A*(yd(:,j)-V(:,k));
                mf(k)=(dji/djk)^(1/(m-1));
            end
            sumU=0;
            for k=1:C
                sumU=sumU+mf(k);
            end
            U(i,j)=1/sumU;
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
    if E0(t-1)<e
        break
    else
    end
end

K=1;
for i=1:C
    sumU=0;
    for j=1:N
        sumU=sumU+((U(i,j))^m);
    end
    sumG=0;
    for j=1:N
        sumG=sumG+(U(i,j)^m)*((yd(:,j)-V(:,i))'*A*(yd(:,j)-V(:,i)));
    end
    gamma(i)=K*sumG/sumU;
end


V=V';


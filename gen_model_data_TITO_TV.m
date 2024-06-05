% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %
%%%% Call script to generate a Random statespace model, and data %%%%
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %

function [data_NUSM, fastInput, fastOutput] = gen_model_data_TITO_TV(sysparam, IST_factors, OST_factors)
    disp('creating system...');

    n0=sysparam.n0;
    fastTs=sysparam.fastTs;
    Tend=sysparam.Tend;
    process_noise=sysparam.process_noise;

    sysparam.Tend = sysparam.Tend;

    %%%%%%% 3rd order
    A=[-0.3    0.003   0.003; 
       0.003 -0.8     0.3; 
       0.003  0.003  -1.20];
    B=[ 1  0    0 ; 
        0  0.7  0;  
        0  0    0.3];
    C=[ 1  0  0 ;  
        0  1  0 ; 
        0  0  1];
    D=zeros(3);

    % A2=[-0.4  0    0; 
    %     0    -0.7  0; 
    %     0     0   -1];
    % A2 = A;

    ssmodel=ss(A,B,C,D);
    % ssmodel2=ss(A2,B,C,D);
    
    X0=sqrt(process_noise)*randn(n0,1);
    [~,fastInput,fastOutput,~]=genIOforRGIA(ssmodel,sysparam,[],sysparam.type,X0);
    % [IOdata1,Input1,Output1,X1]=genIOforRGIA(ssmodel,sysparam,[],type,X0);
    % [IOdata2,Input2,Output2,X2]=genIOforRGIA(ssmodel2,sysparam,[],type,X1(end,:)');
    disp('RandSSdata finished')

    %% get NUSM rate we need data_NUSM only
    disp('begin downsampling (NUSM)...');
    % fastInput  = [Input1(1:end-1,:); Input2];
    % fastOutput = [Output1(1:end-1,:); Output2];

    data_NUSM = downsample_RGIA_NUSM(fastInput,fastOutput,sysparam,IST_factors, OST_factors);
end

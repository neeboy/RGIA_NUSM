% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function data_NUSM = downsample_RGIA_NUSM(Input,Output,sysparam,IST_factors, OST_factors)

    fastTs = sysparam.fastTs;
    Tend = sysparam.Tend;
    time = (0:fastTs:Tend)';
    p = sysparam.p;
    q = sysparam.q;
    data_NUSM.fastTs=fastTs;
    data_NUSM.IST_factors=IST_factors;
    data_NUSM.OST_factors=OST_factors;
    data_NUSM.IST=IST_factors*fastTs;
    data_NUSM.OST=OST_factors*fastTs;
    data_NUSM.class='NUSMAA';

    input_downsample = [];
    output_downsample = [];

    [len,q]=size(Input);
    [len,p]=size(Output);

    for ch=1:q
        if IST_factors(ch) <= 1
            downsample_select = ones(len,1); 
            tmptime=time;
            tmpvalue=Input(:,ch);
        else
            downsample_select = rand(len,1) < 1/IST_factors(ch); 
            tmptime=time(downsample_select);
            tmpvalue=Input(downsample_select,ch);
        end
        input_downsample = [input_downsample downsample_select];        
        data_NUSM.Input{ch}.time=tmptime;
        data_NUSM.Input{ch}.value=tmpvalue;
    end

    downsampling_type = sysparam.downsampling_type;

    switch downsampling_type
        case 'random',
            % 非均匀采样数据，从快采样随机下采样得到
            % 输出从fastTs上随机采样
            for ch=1:p
                if OST_factors(ch) <= 1
                    downsample_select = ones(len,1); 
                    tmptime=time;
                    tmpvalue=Output(:,ch);
                else
                    downsample_select = rand(len,1) < 1/OST_factors(ch);
                    tmptime=time(downsample_select);
                    tmpvalue=Output(downsample_select,ch);
                end
                output_downsample = [output_downsample downsample_select];
                data_NUSM.Output{ch}.time=tmptime;
                data_NUSM.Output{ch}.value=tmpvalue;
            end    
        case 'async',
            % 异步均匀采样数据，从快采样依次下采样得到
            % 输出每个向后错开一个fastTs，一共有p个，因此平均采样间隔就是p* fastTs
            for ch=1:p
                downsample_select = mod((1:len)',p) == mod(ch,p);
                tmptime=time(downsample_select);
                tmpvalue=Output(downsample_select,ch);
                output_downsample = [output_downsample downsample_select];
                data_NUSM.Output{ch}.time=tmptime;
                data_NUSM.Output{ch}.value=tmpvalue;
            end
        case 'sync',
            % 输出每p个fastTs，因此是均匀的下采样
            for ch=1:p
                downsample_select = mod((1:len)',p) == 1;
                tmptime=time(downsample_select);
                tmpvalue=Output(downsample_select,ch);
                output_downsample = [output_downsample downsample_select];
                data_NUSM.Output{ch}.time=tmptime;
                data_NUSM.Output{ch}.value=tmpvalue;
            end    
        otherwise,
    end

    data_NUSM.input_downsample = input_downsample;
    data_NUSM.output_downsample = output_downsample;
    data_NUSM.downsampling_type = downsampling_type;
end

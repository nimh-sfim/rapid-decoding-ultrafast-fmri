%
% This function is a subroutine of makeVenousMap.sh
%
% Originally written by
% Kenshu Koiso (k.koiso@maastrichtuniversity.nl)
% and modified by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)
% 

function func_smoothing(datapath, subject, thr, opt)
   
    fprintf('data path = %s\n',datapath);

    inputpath = sprintf('%s/%s_vesselmap_thr%g%s.nii.gz',datapath,subject,thr,opt);
    outputpath = sprintf('%s/%s_vesselmap_thr%g%s_smoothed',datapath,subject,thr,opt);

    fprintf('input file = %s\n',inputpath);
    fprintf('output file = %s\n',outputpath);

    fprintf('file loading...\n')
    info = niftiinfo(inputpath);
    info.Datatype = 'double';
    data = niftiread(info);
    S = 1
    V = smoothn(data,S);
    niftiwrite(V,outputpath,info,"Compressed",true);
    fprintf('output file was saved\n')
end

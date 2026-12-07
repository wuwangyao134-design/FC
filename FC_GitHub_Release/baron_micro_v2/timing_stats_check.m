function timing_stats_check()
repoRoot = fileparts(fileparts(mfilename('fullpath')));
root = fullfile(repoRoot, 'Compare_nsga_slot', 'R2_Calibrated_Results');
dirs={'20261202_003439','20261202_043228','20261202_134348'};
names={'S1','S5','S7'}; alg='MyNSGA_II';
for k=1:numel(dirs)
    f=dir(fullfile(root,dirs{k},'Experiment_Statistical_Results_*.mat'));
    S=load(fullfile(root,dirs{k},f(end).name));
    ci=find(abs(S.control_seconds-0.10)<1e-12);
    D=S.slot_decisions.(alg);
    [nR,nS]=deal(size(D,2),size(D,3));
    dec=nan(nR,nS); tm=nan(nR,nS); met=false(nR,nS);
    for r=1:nR
        for s=1:nS
            e=D{1,r,s};
            if ~isempty(e)
                dec(r,s)=e(ci).DecisionSeconds;
                tm(r,s)=e(ci).ExecutionTmax;
                met(r,s)=e(ci).DeadlineMet;
            end
        end
    end
    tot=dec+0.10+tm;
    fprintf('\n%s: met %d/%d (%.1f%%)\n',names{k},sum(met(:)),numel(met),100*mean(met(:)));
    fprintf('  decision all : mean %.4f  std %.4f  median %.4f\n',mean(dec(:),'omitnan'),std(dec(:),0,'omitnan'),median(dec(:),'omitnan'));
    fprintf('  decision met : mean %.4f  std %.4f  median %.4f\n',mean(dec(met),'omitnan'),std(dec(met),0,'omitnan'),median(dec(met),'omitnan'));
    fprintf('  Tmax     met : mean %.4f  std %.4f  median %.4f\n',mean(tm(met),'omitnan'),std(tm(met),0,'omitnan'),median(tm(met),'omitnan'));
    fprintf('  total    met : mean %.4f  std %.4f  median %.4f  max %.4f\n',mean(tot(met),'omitnan'),std(tot(met),0,'omitnan'),median(tot(met),'omitnan'),max(tot(met)));
    fprintf('  identity mean(met): mean(dec)+0.10+mean(Tmax) = %.4f vs mean(total) = %.4f (diff %.4f)\n', ...
        mean(dec(met),'omitnan')+0.10+mean(tm(met),'omitnan'),mean(tot(met),'omitnan'), ...
        mean(dec(met),'omitnan')+0.10+mean(tm(met),'omitnan')-mean(tot(met),'omitnan'));
    fprintf('  median sum: %.4f vs median(total) %.4f\n',median(dec(:),'omitnan')+0.10+median(tm(met),'omitnan'),median(tot(met),'omitnan'));
end
end

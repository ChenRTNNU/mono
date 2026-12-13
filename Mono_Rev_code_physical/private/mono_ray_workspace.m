function [guard,paths]=mono_ray_workspace(stem,compact)
% Only own files with this exact new basename. Never sweep output directories.
    guard=[]; paths={};
    if ~compact, return; end
    extensions={'.env','.bty','.sbp','.prt','.ray','.console'};
    paths=strcat(stem,extensions);
    for k=1:numel(paths)
        assert(~isfile(paths{k}) && ~isfolder(paths{k}), ...
            'sonar:OutputExists','已有同名文件，拒绝覆盖 %s',paths{k});
    end
    guard=onCleanup(@()release(paths));
end

function release(paths)
    % java.io.File deletes literally, without globbing or global recycle state.
    for k=1:numel(paths)
        file=java.io.File(paths{k});
        if file.isFile() && ~file.delete()
            warning('sonar:WorkspaceCleanup','未能释放本批文件 %s',paths{k});
        end
    end
end

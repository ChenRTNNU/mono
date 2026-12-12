function [range,depth]=mono_geographic_profile(bathy,lon0,lat0,bearing,samples)
% Trace the same bilinear surface used by griddedInterpolant. Grid crossings
% partition the great circle; interval bounds detect dry interiors even
% when both end depths are positive. No interpolation bridges a NaN cell.
    R=6371.0088;
    sample=double(samples(:));
    A=sind(lat0); B=cosd(lat0)*cosd(bearing);
    turns=R*(atan2(B,A)+(-2:2)*pi);
    split=unique([sample;turns(turns>0 & turns<sample(end)).']);
    split=split(:);
    [x,y]=position(split);
    crossings=[];
    for j=1:numel(split)-1
        for axis=1:2
            if axis==1, nodes=bathy.lon; vals=x; else, nodes=bathy.lat; vals=y; end
            selected=nodes(nodes>min(vals(j:j+1)) & nodes<max(vals(j:j+1)));
            for node=selected(:).'
                root=fzero(@(r)coordinate(r,axis)-node,split(j:j+1));
                crossings(end+1,1)=root; %#ok<AGROW>
            end
        end
    end
    range=unique([split;crossings]);
    tolerance=128*eps(max(1,sample(end)));
    range=range([true;diff(range)>tolerance]); range(end)=sample(end);
    F=griddedInterpolant({bathy.lon,bathy.lat},bathy.depth,'linear','none');
    [x,y]=position(range); depth=F(x,y);
    for j=1:numel(range)-1
        interval_mid=(range(j)+range(j+1))/2;
        [xm,ym]=position(interval_mid);
        ix=find(bathy.lon<=xm,1,'last'); iy=find(bathy.lat<=ym,1,'last');
        if isempty(ix) || isempty(iy) || ix>=numel(bathy.lon) || iy>=numel(bathy.lat)
            stop_missing(j); return;
        end
        z=bathy.depth(ix:ix+1,iy:iy+1);
        if any(~isfinite(z),'all')
            stop_missing(j); return;
        end
        if all(z>0,'all'), continue; end
        coast=first_dry(range(j),range(j+1),0);
        if isfinite(coast)
            keep=range<coast;
            range=[range(keep);coast]; depth=[depth(keep);0];
            return;
        end
    end

    function stop_missing(j)
        % A whole interpolation cell is unknown if any corner is unknown.
        % Keep the preceding known wet points and an explicit gap sentinel.
        cut=range(j);
        keep=range<cut & isfinite(depth);
        range=[range(keep);cut]; depth=[depth(keep);NaN];
    end
    function coast=first_dry(left,right,level)
        [xl,yl]=position(left); [xr,yr]=position(right);
        % A bilinear function takes its extrema over a rectangle at corners.
        % The monotone coordinate interval encloses this piece of the arc.
        bound=F([xl;xl;xr;xr],[yl;yr;yl;yr]);
        coast=Inf;
        if all(bound>0), return; end
        dl=F(xl,yl);
        if dl<=0, coast=left; return; end
        if right-left<=1e-9 || level>=40
            [minimum,value]=fminbnd(@wet_depth,left,right,optimset('TolX',1e-12));
            dr=wet_depth(right);
            if dr<value, minimum=right; value=dr; end
            if value<=0
                coast=fzero(@wet_depth,[left minimum]);
            end
            return;
        end
        recursive_mid=(left+right)/2;
        coast=first_dry(left,recursive_mid,level+1);
        if ~isfinite(coast), coast=first_dry(recursive_mid,right,level+1); end
    end
    function d=wet_depth(r)
        [xx,yy]=position(r); d=F(xx,yy);
    end
    function v=coordinate(r,axis)
        [xx,yy]=position(r);
        if axis==1, v=xx; else, v=yy; end
    end
    function [lon,lat]=position(r)
        rho=r/R;
        lat=asind(max(-1,min(1,A*cos(rho)+B*sin(rho))));
        lon=lon0+atan2d(sin(rho)*sind(bearing)*cosd(lat0),cos(rho)-A*sind(lat));
        lon=lon0+mod(lon-lon0+180,360)-180;
        lon(r==0)=lon0; lat(r==0)=lat0;
    end
end

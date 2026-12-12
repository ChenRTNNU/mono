function [polygons,shore]=mono_bilinear_land_polygons(x,y,z)
% Land of a bilinear interpolation cell. The exact zero is a rational curve;
% chord approximation is bounded to 1e-6 of a cell coordinate (display only).
% The same curves supply the visible shoreline, including saddle topology.
    a=z(1,1); b=z(1,2)-a; c=z(2,1)-a; d=z(2,2)-a-b-c;
    cuts=[0 .5 1];
    if b~=0, cuts(end+1)=-a/b; end
    if b+d~=0, cuts(end+1)=-(a+c)/(b+d); end
    if d~=0, cuts(end+1)=-c/d; end
    cuts=unique(cuts(cuts>=0 & cuts<=1));
    polygons={}; shore={};
    for j=1:numel(cuts)-1
        l=cuts(j); r=cuts(j+1); m=(l+r)/2;
        low=a+b*m; high=low+c+d*m;
        if low>0 && high>0, continue; end
        if low<=0 && high<=0
            p=[l 0;r 0;r 1;l 1];
        else
            curve=refine(l,r,root(l),root(r),0);
            shore{end+1}=project(curve); %#ok<AGROW>
            if low<=0
                p=[l 0;r 0;flipud(curve)];
            else
                p=[curve;r 1;l 1];
            end
        end
        polygons{end+1}=project(p); %#ok<AGROW>
    end
    if d~=0
        u=-c/d;
        if u>=0 && u<=1 && abs(a+b*u)<=64*eps(max(1,max(abs(z),[],'all')))
            shore{end+1}=project([u 0;u 1]);
        end
    end
    function v=root(u)
        denominator=c+d*u;
        if abs(denominator)<=32*eps(max(1,abs(c)+abs(d)))
            v=-b/d;
        else
            v=-(a+b*u)/denominator;
        end
        v=max(0,min(1,v));
    end
    function p=refine(l,r,vl,vr,level)
        q=l+(r-l)*[.25 .5 .75];
        v=arrayfun(@root,q);
        linear=vl+(vr-vl)*[.25 .5 .75];
        if max(abs(v-linear))<=1e-6 || level>=24
            p=[l vl;r vr];
        else
            p1=refine(l,q(2),vl,v(2),level+1);
            p2=refine(q(2),r,v(2),vr,level+1);
            p=[p1;p2(2:end,:)];
        end
    end
    function p=project(p)
        p(:,1)=x(1)+diff(x)*p(:,1);
        p(:,2)=y(1)+diff(y)*p(:,2);
    end
end

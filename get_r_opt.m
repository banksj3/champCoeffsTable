function [rL,rR,kappa,A,info] = get_r_opt( theta,beta,lambda,method,file )
%% Optimal CHAMP interface coefficients r_L, r_R in [0,1] (BDF2 table by default;
%% BDF4 with file = champ_order4.h5) from the precomputed tables.
%%
%%   [rL,rR]                  = get_r_opt( theta,beta,lambda )
%%   [rL,rR,kappa,A,info]     = get_r_opt( theta,beta,lambda,method,file )
%%
%% Inputs (arrays of equal size, or scalars):
%%   theta  = K_L/K_R,  beta = D_L/D_R,  lambda = dt*D_L/h^2
%%   method : 'linear' (default) or 'nearest'
%%   file   : table (default champ_order2.h5 next to this function; champ_order4.h5 for BDF4)
%%
%% The interface condition on each side is (1-r)*N[T] + r*D[T] (r = 0 Neumann,
%% r = 1 Dirichlet); the Robin weight is p = r/(1-r) (see get_p_opt).
%%
%% The table holds nine families of optima (region types: A, Ap, NI, IN, ND, DN, ID, DI, DD;
%% see README). Each family is evaluated separately, then the best one is returned:
%%   'linear'  : trilinear interpolation in log10(theta), log10(beta), log10(lambda)
%%               per family, of r in the measure log(r+0.01) and of the tracked and
%%               verified max|A|. A family takes part only if it is stable at all
%%               surrounding table nodes that carry weight (at a table node: that
%%               node). Among those, the family chosen at the nearest node is used if
%%               it takes part, otherwise the selection rule below. The interpolated r
%%               has not itself been verified. Where no family is stable at all the
%%               surrounding nodes, the least-unstable family present at all of them is
%%               used (info.method = 'linearAny'), else the least-unstable family at the
%%               nearest node ('nearestAny'). These may be unstable: check info.Amax.
%%   'nearest' : the nearest table node, with the family chosen there. Every value
%%               returned has been verified at that node; where no family is stable
%%               there, the least-unstable one ('nearestAny').
%% Outside the table range (theta, beta in [1e-6,1e6], lambda in [1,1e8]) the
%% values of the nearest table node (on the boundary of the table) are returned,
%% with info.method = 'nearestExtrap' and a warning; they are not verified at the
%% query point.
%% Selection rule (stability first): the smallest verified max|A|; families within
%% max(1.01 Amin, Amin+0.005) of it count as tied, and among those the smallest
%% tracked minimax value A* wins, with ties resolved toward the family chosen at
%% neighbouring nodes.
%%
%% Outputs:
%%   rL, rR : coefficients, always returned (NaN only for invalid input, not positive
%%            and finite). Where no stable coefficients exist they are the least-unstable
%%            ones: info.Amax > 1 then indicates the expected instability.
%%   kappa  : [size(theta) x 4] wavenumbers of the (up to 4) tracked peaks of
%%            |A(kappa)| of the chosen family, largest |A| first (NaN = no peak),
%%            from the table node nearest the query (an estimate for 'linear')
%%   A      : [size(theta) x 4] complex amplification factors of those peaks
%%   info   : Amax   verified max|A| over all roots and kappa (interpolated for 'linear')
%%            Astar  tracked minimax value A*
%%            family index of the chosen family (0 none stable, NaN invalid input)
%%            families  family names
%%            active [size x 4] peak is in the minimax active set
%%            method per query: 'linear', 'nearest' (stable family), 'linearAny',
%%                   'nearestAny' (least-unstable family; stability not guaranteed),
%%                   'nearestExtrap' (outside the table range) or 'invalid'

  persistent T
  if( nargin < 4 || isempty(method) ), method = 'linear'; end
  if( nargin < 5 || isempty(file) ), file = fullfile( fileparts(mfilename('fullpath')),'champ_order2.h5' ); end
  if( ~isfile(file) && isfile(fullfile(fileparts(mfilename('fullpath')),file)) ), file = fullfile( fileparts(mfilename('fullpath')),file ); end   % bare name: next to this function
  if( isempty(T) || ~strcmp(T.file,file) ), T = loadTable( file ); end
  sz = size(theta); n = numel(theta);
  X = [theta(:) beta(:) lambda(:)].';
  valid = all( isfinite(X) & X > 0,1 );
  X(:,~valid) = 1; q = log10( X );
  g = {T.lt,T.lb,T.ll}; nF = numel(T.names);
  inR = valid;
  for d = 1:3, inR = inR & q(d,:) >= g{d}(1)-1e-12 & q(d,:) <= g{d}(end)+1e-12; end

  % nearest node (always needed: family choice, peaks, fallback)
  idx = ones(3,n);
  for d = 1:3, idx(d,:) = min( max( round((q(d,:)-g{d}(1))/(g{d}(2)-g{d}(1)))+1,1 ),numel(g{d}) ); end
  nn = sub2ind( T.sz,idx(1,:),idx(2,:),idx(3,:) );
  bestN = T.best(nn); bestN(~valid) = 0; anyN = T.bestAny(nn); anyN(~valid) = 0;

  useLin = strcmpi(method,'linear');
  if( ~useLin && ~strcmpi(method,'nearest') ), error( 'get_r_opt: unknown method %s',method ); end
  fam = bestN; rLq = nan(1,n); rRq = rLq; Am = rLq; As = rLq; how = repmat( {'nearest'},1,n );
  if( useLin )
    lo = ones(3,n); w = zeros(3,n);
    for d = 1:3
      s = (q(d,:)-g{d}(1))/(g{d}(2)-g{d}(1));
      lo(d,:) = min( max( floor(s)+1,1 ),numel(g{d})-1 ); w(d,:) = min( max( s-(lo(d,:)-1),0 ),1 );
    end
    bl = @(r) log(r+0.01);
    RL = nan(nF,n); RR = RL; AT = RL; AM = RL; ok = false(nF,n); okP = ok;
    for f = 1:nF
      B = T.F(f); acc = zeros(4,n); okf = true(1,n); okp = true(1,n);
      for c = 0:7
        b = bitget( c,1:3 ).';
        li = sub2ind( T.sz,lo(1,:)+b(1),lo(2,:)+b(2),lo(3,:)+b(3) );
        wc = prod( b.*w+(1-b).*(1-w),1 );
        on = wc >= 1e-12;                                  % corners with zero weight do not count
        okf = okf & ( B.stable(li) | ~on ); okp = okp & ( B.present(li) | ~on );
        v = [bl(B.rL(li)); bl(B.rR(li)); B.Atracked(li); B.Amax(li)]; v(:,~on) = 0;
        acc = acc+wc.*v;
      end
      RL(f,:) = min( max(exp(acc(1,:))-0.01,0),1 ); RR(f,:) = min( max(exp(acc(2,:))-0.01,0),1 );
      AT(f,:) = acc(3,:); AM(f,:) = acc(4,:); ok(f,:) = okf & inR; okP(f,:) = okp & inR;
    end
    sel = selectFamily( AT,AM,ok );
    useN = bestN > 0; useN(useN) = ok( sub2ind(size(ok),bestN(useN),find(useN)) );   % the nearest node's family, where valid
    sel(useN) = bestN(useN);
    j = find( sel > 0 ); li = sub2ind( size(RL),sel(j),j );
    rLq(j) = RL(li); rRq(j) = RR(li); Am(j) = AM(li); As(j) = AT(li); fam(j) = sel(j); how(j) = {'linear'};
    % no family stable at all surrounding nodes: the least-unstable family present at all of them
    M = AM; M(~okP) = Inf; [m,sa] = min( M,[],1 ); j = find( sel == 0 & isfinite(m) & valid );
    li = sub2ind( size(RL),sa(j),j );
    rLq(j) = RL(li); rRq(j) = RR(li); Am(j) = AM(li); As(j) = AT(li); fam(j) = sa(j); how(j) = {'linearAny'};
  end
  % nearest-node values where no interpolated family was available
  j = find( isnan(rLq) & bestN > 0 & (~useLin | ~inR) );
  for i = j
    B = T.F(bestN(i)); rLq(i) = B.rL(nn(i)); rRq(i) = B.rR(nn(i)); Am(i) = B.Amax(nn(i)); As(i) = B.Atracked(nn(i)); fam(i) = bestN(i);
  end
  % still nothing: the least-unstable family at the nearest node (stability not guaranteed)
  j = find( isnan(rLq) & anyN > 0 );
  for i = j
    B = T.F(anyN(i)); rLq(i) = B.rL(nn(i)); rRq(i) = B.rR(nn(i)); Am(i) = B.Amax(nn(i)); As(i) = B.Atracked(nn(i)); fam(i) = anyN(i); how(i) = {'nearestAny'};
  end
  fam(isnan(rLq)) = 0;
  how( valid & ~inR ) = {'nearestExtrap'};
  how( valid & fam == 0 ) = {'none'};
  how( ~valid ) = {'invalid'};

  % peaks of the chosen family at the nearest node
  K = nan(n,4); Ap = complex(K,K); act = false(n,4);
  for i = find( fam > 0 )
    B = T.F(fam(i));
    K(i,:) = B.peakKappa(:,nn(i)).'; Ap(i,:) = complex( B.peakAreal(:,nn(i)),B.peakAimag(:,nn(i)) ).'; act(i,:) = B.peakActive(:,nn(i)).' > 0;
  end

  fam = double(fam); fam(~valid) = NaN;
  if( any(valid & ~inR) ), warning( 'get_r_opt:range','%d of %d queries outside the table range: values of the nearest table node returned',sum(valid & ~inR),n ); end
  if( any(~valid) ), warning( 'get_r_opt:invalid','%d of %d queries with non-positive or non-finite parameters: NaN returned',sum(~valid),n ); end
  rL = reshape( rLq,sz ); rR = reshape( rRq,sz );
  kappa = reshape( K,[sz 4] ); A = reshape( Ap,[sz 4] );
  if( isvector(theta) || isscalar(theta) ), kappa = reshape( K,[n 4] ); A = reshape( Ap,[n 4] ); end
  info.Amax = reshape( Am,sz ); info.Astar = reshape( As,sz ); info.family = reshape( fam,sz );
  info.families = T.names; info.active = act; info.method = reshape( how,sz );
end

function best = selectFamily( Atr,Amax,ok )
  % rows: families, columns: queries. Stability first: tie set = stable families with
  % verified max|A| within max(1.01*min, min+0.005) of the smallest; among them the
  % smallest tracked minimax A*
  M = Amax; M(~ok) = Inf;
  Mmin = min( M,[],1 ); cap = max( 1.01*Mmin,Mmin+0.005 );
  tie = ok & M <= cap;
  T = Atr; T(~tie) = Inf; T(tie & isnan(T)) = realmax;
  [m,best] = min( T,[],1 ); best( ~isfinite(m) | ~any(tie,1) ) = 0;
end

function T = loadTable( file )
  T.file = file;
  T.lt = log10( h5read(file,'/theta') ); T.lb = log10( h5read(file,'/beta') ); T.ll = log10( h5read(file,'/lambda') );
  T.lt = T.lt(:).'; T.lb = T.lb(:).'; T.ll = T.ll(:).';
  T.sz = [numel(T.lt) numel(T.lb) numel(T.ll)];
  T.best = h5read( file,'/best' );
  try, T.bestAny = h5read( file,'/bestAny' ); catch, T.bestAny = T.best; end
  T.names = strsplit( h5readatt(file,'/','families'),',' );
  for f = 1:numel(T.names)
    for v = {'rL','rR','Atracked','Amax','status','peakKappa','peakAreal','peakAimag','peakActive'}
      T.F(f).(v{1}) = h5read( file,['/' T.names{f} '/' v{1}] );
    end
    T.F(f).stable = T.F(f).status > 0 & T.F(f).Amax <= 1+1e-6;
    T.F(f).present = T.F(f).status ~= 0 & isfinite(T.F(f).rL) & isfinite(T.F(f).Amax);
    T.F(f).peakKappa = reshape( T.F(f).peakKappa,4,[] ); T.F(f).peakAreal = reshape( T.F(f).peakAreal,4,[] );
    T.F(f).peakAimag = reshape( T.F(f).peakAimag,4,[] ); T.F(f).peakActive = reshape( T.F(f).peakActive,4,[] );
  end
end

addpath('~/bitbucket/finufft/matlab')

tic
ms = 10 
mt = 14 
mu = 12
  
n1 = ms^2/2
n2 = mt^2/2
n3 = mu^2/2

%ms = 2
%mt = 2 
%mu = 2
  
%n1 = 2
%n2 = 2
%n3 = 2

%ms = 128/2
%mt = 128/2
%mu = 128/2
  
%n1 = 128/2
%n2 = 128/2
%n3 = 128/2

ms = 24*3
mt = 16*3
mu = 18*3

n1 = 16*3
n2 = 18*3
n3 = 24*3

k1 = [-n1/2: (n1-1)/2];
k2 = [-n2/2: (n2-1)/2];
k3 = [-n3/2: (n3-1)/2];
nj = n1*n2*n3

j = [1:nj];
j = j(:);

xx = pi * cos(-pi*k1/nj);
yy = pi * cos(-pi*k2/nj);
zz = pi * cos(-pi*k3/nj);
[xj, yj, zj] = meshgrid(xx, yy, zz);
xj = xj(:);
yj = yj(:);
zj = zj(:);
cj = complex( sin(pi*j/n1), cos(pi*j/n2)) .* cos(pi*j/n3);
cj = randn(nj,1);

%rand('seed',1)
%randn('seed',1)
%xj = rand(nj,1)*2*pi-pi;
%yj = rand(nj,1)*2*pi-pi;
%zj = rand(nj,1)*2*pi-pi;
%cj = randn(nj,1);

%xj = sort(xj);
%yj = sort(yj);
%zj = sort(zj);

toc

format shorte

iflag = +1;

disp('=== direct ===')
tic
fk0 = dirft3d1(nj,xj,yj,zj,cj,iflag,ms,mt,mu)*nj;
fk0 = fk0(:);
toc

tic
cj0 = dirft3d2(nj,xj,yj,zj,iflag,ms,mt,mu,fk0);
toc


disp('=== type 1 ===')
eps = 1e-2
tic
  fk1 = finufft3d1(xj,yj,zj,cj,iflag,eps,ms,mt,mu);
toc
fk1 = fk1(:);

%%abs_error=norm(fk0-fk1,2)
rel_error=norm(fk0-fk1,2)/norm(fk0,2)

eps = 1e-4
tic
  fk1 = finufft3d1(xj,yj,zj,cj,iflag,eps,ms,mt,mu);
toc
fk1 = fk1(:);

%%abs_error=norm(fk0-fk1,2)
rel_error=norm(fk0-fk1,2)/norm(fk0,2)

eps = 1e-8
tic
  fk1 = finufft3d1(xj,yj,zj,cj,iflag,eps,ms,mt,mu);
toc
fk1 = fk1(:);

%%abs_error=norm(fk0-fk1,2)
rel_error=norm(fk0-fk1,2)/norm(fk0,2)

eps = 1e-12
tic
  fk1 = finufft3d1(xj,yj,zj,cj,iflag,eps,ms,mt,mu);
toc
fk1 = fk1(:);

%%abs_error=norm(fk0-fk1,2)
rel_error=norm(fk0-fk1,2)/norm(fk0,2)

  fk0 = reshape(fk0, ms,mt,mu);
disp('=== type 2 ===')
eps = 1e-2
tic
  cj1 = finufft3d2(xj,yj,zj,iflag,eps,fk0);
toc

%%abs_error=norm(cj0-cj1,2)
rel_error=norm(cj0-cj1,2)/norm(cj0,2)

eps = 1e-4
tic
  cj1 = finufft3d2(xj,yj,zj,iflag,eps,fk0);
toc

%%abs_error=norm(cj0-cj1,2)
rel_error=norm(cj0-cj1,2)/norm(cj0,2)

eps = 1e-8
tic
  cj1 = finufft3d2(xj,yj,zj,iflag,eps,fk0);
toc

%%abs_error=norm(cj0-cj1,2)
rel_error=norm(cj0-cj1,2)/norm(cj0,2)

eps = 1e-12
tic
  cj1 = finufft3d2(xj,yj,zj,iflag,eps,fk0);
toc

%%abs_error=norm(cj0-cj1,2)
rel_error=norm(cj0-cj1,2)/norm(cj0,2)

stop
disp('=== direct ===')


[f1, f2, f3] = meshgrid([-ms/2:(ms-1)/2],[-mt/2:(mt-1)/2],[-mu/2:(mu-1)/2]);
tic
fk0 = dirft3d3(nj,xj,yj,zj,cj,iflag,ms*mt*mu,f1,f2,f3);
toc
fk0 = fk0(:);
f1 = f1(:);
f2 = f2(:);
f3 = f3(:);
cj = cj(:);

disp('=== type 3 ===')
eps = 1e-2
tic
  fk1 = finufft3d3(xj,yj,zj,cj,iflag,eps,f1,f2,f3);
toc

%%abs_error=norm(fk0-fk1,2)
rel_error=norm(fk0-fk1,2)/norm(fk0,2)

eps = 1e-4
tic
  fk1 = finufft3d3(xj,yj,zj,cj,iflag,eps,f1,f2,f3);
toc

%%abs_error=norm(fk0-fk1,2)
rel_error=norm(fk0-fk1,2)/norm(fk0,2)

eps = 1e-8
tic
  fk1 = finufft3d3(xj,yj,zj,cj,iflag,eps,f1,f2,f3);
toc

%%abs_error=norm(fk0-fk1,2)
rel_error=norm(fk0-fk1,2)/norm(fk0,2)

eps = 1e-12
tic
  fk1 = finufft3d3(xj,yj,zj,cj,iflag,eps,f1,f2,f3);
toc

%%abs_error=norm(fk0-fk1,2)
rel_error=norm(fk0-fk1,2)/norm(fk0,2)

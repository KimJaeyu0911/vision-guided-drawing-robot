function project()
% 로봇프로그래밍 Final Project
% 정육면체 면에 그려진 한 붓 그림을 RGB-D 카메라로 보고, 종이 위에 펜으로 따라 그리는 로봇
% HW3의 5관절 로봇을 그대로 쓰고, 툴 위에 펜(아래 방향)과 RGB-D 카메라(앞 방향)를 단다.
%
%   PART 1 : 정육면체 찾기  - 툴을 숙여(phi = -90도) 위에서 찍고, depth로 정육면체 위치와 회전각을 구한다
%   PART 2 : 수직 정렬      - 그림 면의 법선 n을 구하고, 카메라 광축을 -n에 맞춰 정면에서 찍는다
%   PART 3 : 선 추출        - Canny로 edge를 따고, 세로 부분은 왼→오(Gx > 0), 가로 부분은 위→아래(Gy > 0)로 밝아지는 edge만 쓴다
%   PART 4 : 궤적 생성      - 점을 한 붓 순서로 정렬하고, 종이 좌표로 옮긴 뒤 Catmull-Rom 곡선을 만든다
%   PART 5 : 그리기         - point-to-point로 접근하고, IK로 곡선을 따라가며 종이에 그린다
%
% CoppeliaSim에서 빈 씬(File > New scene)을 열고, 시뮬레이션을 정지한 상태에서 project를 실행한다.
%
% 로봇 (HW3와 같은 평면 3R 상대각 방식):
%   J1  th1 : 수직축 둘레의 몸통 회전
%   J2  th2 : 수평선 기준 링크 1 각도              (길이 L1)
%   J3  th3 : 링크 1 기준 링크 2 상대각            (길이 L2)
%   J4  th4 : 링크 2 기준 툴 링크 상대각           (길이 L3), phi = th2+th3+th4 = 툴 기울기
%   J5  th5 : 툴 자체 회전, phi = 0일 때 yaw = th1 + th5
addCoppeliaPath();
client = RemoteAPIClient(); sim = client.require('sim');
assert(sim.getSimulationState()==sim.simulation_stopped,'Stop the simulation before running.');

% ---------------- 준비 ----------------
c = cfg();
root = fileparts(mfilename('fullpath'));
out = fullfile(root,'results',['run_' datestr(now,'yyyymmdd_HHMMSS')]);
mkdir(out); fprintf('Results folder: %s\n',out);
h = buildScene(sim,c);
sim.setStepping(true);
guard = onCleanup(@() stopRun(sim));
sim.startSimulation(); sim.step();
drawH = sim.addDrawingObject(sim.drawing_lines,4,0,-1,100000,[0.10 0.25 0.80]);
trail = zeros(0,3); penPrev = [];

% ---------------- FK 검사: 내 FK 식과 시뮬레이터 TCP 자세 비교 (위치 + 회전) ----------------
tests = [c.ovTCP -pi/2 0; 0.25 0.05 0.12 0 0.3; 0.20 -0.10 0.08 0.4 -0.5];
for k = 1:size(tests,1)
    driveTo(ikq(tests(k,1:3),tests(k,4),tests(k,5),c));
    Ts = getT(sim,h.tcp,h.base); Tf = fk(readQ(),c);
    eP = 1000*norm(Ts(1:3,4)-Tf(1:3,4)); eR = norm(Ts(1:3,1:3)-Tf(1:3,1:3));
    assert(eP < 1 && eR < 1e-3,'FK mismatch at test %d: %.3f mm, rotation %.4f',k,eP,eR);
end
fprintf('FK check passed (position and rotation, including phi = -90 deg).\n');

% ================= PART 1: 위에서 내려다보며 정육면체 찾기 =================
Sov = [c.ovTCP -pi/2 0];                          % [TCP 위치, phi, q5]
driveTo(ikq(Sov(1:3),Sov(4),Sov(5),c));
[T1,img1,Z1] = capture();
imwrite(img1,fullfile(out,'p1_overview.png')); saveDepth(out,'p1_overview_depth.png',Z1);
P = backproject(Z1,T1,c);                         % 모든 픽셀의 base 좌표 (H*W x 3)
rad = hypot(P(:,1),P(:,2));
cand = P(:,3) > c.cubeMinZ & P(:,3) < c.cubeMaxZ & rad > c.minR & Z1(:) < 0.99*c.far;
assert(nnz(cand) > 50,'Cube not found in the overview image.');
topZ = max(P(cand,3));
top = cand & P(:,3) > topZ - 0.004;               % 정육면체 윗면 픽셀
[ctr,th,side] = squareFit(P(top,1:2));
psiK = th + (0:3)*pi/2;                           % 네 옆면의 법선 방향 후보
toBase = -ctr/norm(ctr);
[~,kk] = max(cos(psiK)*toBase(1) + sin(psiK)*toBase(2));   % base를 가장 많이 향하는 면 = 그림 면
psi = psiK(kk); n = [cos(psi) sin(psi) 0];
F = [ctr + n(1:2)*side/2, topZ - side/2];         % 그림 면 중심
cubeGT = vec(sim.getObjectPosition(h.cube,h.base)); faceGT = vec(sim.getObjectPosition(h.face,h.base));
yawErr = rad2deg(abs(wrapPi(4*(th - c.cubeYaw))/4));      % 90도 주기로 비교
fprintf('Part 1: cube centre (%.4f, %.4f) m, top z %.4f m, side %.1f mm, yaw %.2f deg (error %.2f deg)\n', ...
    ctr,topZ,1000*side,rad2deg(th),yawErr);
fprintf('        face centre est (%.4f, %.4f, %.4f), truth (%.4f, %.4f, %.4f), error %.2f mm\n', ...
    F,faceGT,1000*norm(F-faceGT));
saveCubeDetect(out,P,cand,top,ctr,th,side,n,cubeGT,c);

% ================= PART 2: 그림 면에 수직으로 정렬하고 촬영 =================
yawF = atan2(-n(2),-n(1));                        % 광축(+x_E)을 -n 방향으로
camF = F + c.viewDist*n;
tcpF = camF - c.camOffset(1)*[cos(yawF) sin(yawF) 0];
Sface = state(tcpF,yawF);
moveState(Sov,Sface);
[~,img2,Z2] = capture();
imwrite(img2,fullfile(out,'p2_face.png')); saveDepth(out,'p2_face_depth.png',Z2);
[tilt,Zc] = planeCheck(Z2,c);                     % 면 법선과 광축 사이 각도 (0이면 정확히 수직)
fprintf('Part 2: camera-to-face distance %.4f m, tilt between face normal and optical axis %.3f deg\n',Zc,tilt);

% ================= PART 3: Canny + 한쪽 경계만 남기기 (Gx, Gy 중 큰 쪽으로 판정) =================
I = gray(img2);
E = cannyEdges(I);
Gx = filter2([-1 0 1; -2 0 2; -1 0 1],I);        % 오른쪽 밝기 - 왼쪽 밝기 (Sobel)
Gy = filter2([-1 -2 -1; 0 0 0; 1 2 1],I);        % 아래쪽 밝기 - 위쪽 밝기 (Sobel)
mask = abs(Z2 - Zc) < 0.01;                       % 그림 면에 해당하는 픽셀
mask = conv2(double(mask),ones(2*c.erode+1),'same') == (2*c.erode+1)^2;   % 면 테두리 edge 제거
oneSide = (abs(Gx) >= abs(Gy) & Gx > 0) | (abs(Gy) > abs(Gx) & Gy > 0);   % 선의 양쪽 경계 중 정확히 한쪽
keep = E & oneSide & mask;
saveEdges(out,E,keep);
[r,col] = find(keep);
assert(numel(r) > 20,'Too few edge pixels on the face.');
u = col - 0.5; v = r - 0.5; zp = Z2(sub2ind(size(Z2),r,col));
f = c.K(1,1);
Pf = [(u-c.K(1,3)).*zp/f, -(v-c.K(2,3)).*zp/f];   % 면 위 실제 좌표 (a: 오른쪽, b: 위쪽), m
fprintf('Part 3: Canny edges %d px, kept (one side, on face) %d px\n',nnz(E & mask),numel(r));

% ================= PART 4: 점 정렬 -> 종이 좌표 -> Catmull-Rom =================
ord = orderPoints(Pf,r,col,size(keep));
path = Pf(ord,:);
wpFace = resampleArc(path,c.ds);
toPaper = @(ab) [c.paperCenter(1) + c.scale*ab(:,2), c.paperCenter(2) - c.scale*ab(:,1)];
wp = toPaper(wpFace);
curve = catmullRom(wp,c.nSub);
fprintf('Part 4: ordered %d points -> %d waypoints -> %d curve samples\n',size(path,1),size(wp,1),size(curve,1));
savePlan(out,path,wpFace,wp,curve,c);

% ================= PART 5: point-to-point 접근 + IK로 그리기 =================
tipZ = c.paperTop;
Sabove = state(tcpOfTip([curve(1,:) tipZ+c.liftZ],0,c),0);
Sstart = state(tcpOfTip([curve(1,:) tipZ],0,c),0);
moveState(Sface,Sabove);                          % 툴 방향도 -n에서 yaw = 0으로 바뀐다
moveState(Sabove,Sstart);                         % 펜 내리기
for k = 1:size(curve,1)
    tcp = tcpOfTip([curve(k,:) tipZ],0,c);
    driveTo(ikq(tcp,0,wrapPi(-atan2(tcp(2),tcp(1))),c));
end
Send = state(tcpOfTip([curve(end,:) tipZ],0,c),0);
moveState(Send,state(tcpOfTip([curve(end,:) tipZ+c.liftZ],0,c),0));   % 펜 들기
ideal = toPaper(c.S);
[rmsE,maxE,covE] = drawError(trail,ideal);
fprintf('Part 5: drawn %d points, error to the ideal shape RMS %.2f mm, max %.2f mm, coverage gap %.2f mm\n', ...
    size(trail,1),1000*rmsE,1000*maxE,1000*covE);
saveDrawing(out,trail,ideal,curve,c);
input('Done. Press Enter to stop the simulation (the drawing disappears when it stops)...','s');

    % ===== 내부 함수 (sim, h, c, trail, penPrev를 함께 사용) =====
    function q = readQ()
        q = zeros(1,5);
        for j = 1:5, q(j) = sim.getJointPosition(h.j(j)); end
    end
    function driveTo(q)                               % kinematic 관절: 각도를 놓고 한 step 진행
        for j = 1:5, sim.setJointPosition(h.j(j),q(j)); end
        sim.step();
        penCheck();
    end
    function penCheck()                               % 펜 끝이 종이에 닿아 있으면 선을 남긴다
        tip = vec(sim.getObjectPosition(h.penTip,sim.handle_world));
        if tip(3) < c.paperTop + c.penTouch
            if ~isempty(penPrev), sim.addDrawingObjectItem(drawH,[penPrev tip]); end
            penPrev = tip; trail(end+1,:) = tip;
        else
            penPrev = [];
        end
    end
    function moveState(A,B)                           % 두 상태 사이를 3차 다항식 s(t)로 보간
        nS = max(1,round(c.segTime/sim.getSimulationTimeStep()));
        for j = 1:nS
            s = cubicS(j/nS);
            p = A(1:3) + s*(B(1:3)-A(1:3));
            ph = A(4) + s*(B(4)-A(4));
            q5 = A(5) + s*wrapPi(B(5)-A(5));
            driveTo(ikq(p,ph,q5,c));
        end
    end
    function [T,img,Z] = capture()
        [~,T] = fk(readQ(),c);                        % FK로 카메라 자세 계산
        sim.handleVisionSensor(h.cam);
        [buf,res] = sim.getVisionSensorImg(h.cam); res = vec(res);
        if iscell(buf), buf = cell2mat(buf); end
        if isa(buf,'int8'), buf = typecast(buf(:),'uint8'); else, buf = uint8(buf(:)); end
        img = flipud(permute(reshape(buf,3,res(1),res(2)),[3 2 1]));
        d = sim.getVisionSensorDepth(h.cam,1);        % options = 1 -> 미터 단위
        if iscell(d), d = cell2mat(d); end
        if isa(d,'int8'), d = typecast(d(:),'uint8'); end
        if isa(d,'uint8') && numel(d) == 4*res(1)*res(2), d = typecast(d(:),'single'); end
        d = double(d(:));
        assert(numel(d) == res(1)*res(2),'Unexpected depth buffer size (%d values).',numel(d));
        Z = flipud(reshape(d,res(1),res(2)).');       % RGB와 똑같이 뒤집는다
    end
end

% =====================================================================
% 설정값 (단위 m, 기저 좌표계는 바닥, +z가 위쪽)
function c = cfg()
c.h0 = 0.10; c.L1 = 0.20; c.L2 = 0.20; c.L3 = 0.05;   % 로봇 (HW3와 같음)
c.W = 640; c.H = 480; c.fov = pi/2; c.near = 0.01; c.far = 1.0;
f = (c.W/2)/tan(c.fov/2); c.K = [f 0 c.W/2; 0 f c.H/2; 0 0 1];
c.camOffset = [0.02 0 0];                             % 카메라: TCP 앞 20 mm, 광축 = +x_E
c.penOffset = -0.025; c.penLen = 0.04;                % 펜: TCP 뒤 25 mm, 아래로 40 mm
c.plateThick = 0.004;                                 % 작업대 윗면 z = 0
c.paperCenter = [0.26 0]; c.paperSize = [0.15 0.21]; c.paperThick = 0.0005;
c.paperTop = c.paperThick;
c.cubeSide = 0.06; c.pedestal = [0.05 0.06];          % 정육면체 한 변, 받침대 [한 변, 높이]
c.cubeXY = [0.14 0.30];                               % 장면 생성과 정답 비교에만 사용 (알고리즘은 모름)
c.cubeYaw = atan2(-c.cubeXY(2),-c.cubeXY(1)) + deg2rad(25);   % 그림 면 법선 = base 방향에서 25도 회전
c.shape = 'S';                                        % 그림 모양: 'S', 'Z', 'W', 'heart', 'spiral'
c.S = shapePts(c.shape);                              % 면 좌표 (a, b) 점 목록, ±0.025 m 안
c.inkW = 0.0015; c.inkT = 0.0003;                     % 선 굵기 1.5 mm
c.ovTCP = [0.16 0.20 0.32];                           % 관측 자세 TCP (phi = -90도)
c.cubeMinZ = 0.08; c.cubeMaxZ = 0.25; c.minR = 0.15;  % 정육면체 후보 픽셀 조건
c.viewDist = 0.10;                                    % 정면 촬영 거리
c.erode = 6;                                          % 면 마스크 침식 (px)
c.ds = 0.002; c.nSub = 6; c.scale = 2.0;              % waypoint 간격(면 기준), 구간당 샘플 수, 종이 배율
c.liftZ = 0.03; c.penTouch = 0.001;                   % 펜 들어올림 높이, 접촉 판정
c.segTime = 1.5;                                      % point-to-point 한 구간 시간
end

function S = shapePts(name)                           % 면 좌표 (a: 오른쪽, b: 위쪽), 단위 m
switch name
    case 'S',  S = sCurve(0.012);                     % 높이 4R = 48 mm
    case 'Z',  S = densify([-0.018 0.02; 0.018 0.02; -0.018 -0.02; 0.018 -0.02]);
    case 'W',  S = densify([-0.022 0.02; -0.011 -0.02; 0 0.01; 0.011 -0.02; 0.022 0.02]);
    case 'heart'
        t = linspace(0,2*pi,240).';
        S = 0.0014*[16*sin(t).^3, 13*cos(t)-5*cos(2*t)-2*cos(3*t)-cos(4*t)];
    case 'spiral'
        t = linspace(0,4*pi,240).'; rr = 0.002 + 0.0017*t;
        S = [rr.*cos(t), rr.*sin(t)];
    otherwise
        error('Unknown shape: %s',name);
end
assert(all(abs(S(:)) <= 0.025),'Shape must stay within +-0.025 m on the face.');
end
function S = densify(V)                               % 꼭짓점 사이를 0.5 mm 간격 점으로 채운다
S = V(1,:);
for k = 1:size(V,1)-1
    n = max(1,ceil(norm(V(k+1,:)-V(k,:))/0.0005));
    S = [S; V(k,:) + (1:n).'/n.*(V(k+1,:)-V(k,:))]; %#ok<AGROW>
end
end

function S = sCurve(R)                                % 면 좌표 (a: 오른쪽, b: 위쪽)의 S자
a1 = deg2rad(20 + 250*(0:60)/60); a2 = deg2rad(90 - 250*(1:60)/60);
S = [R*cos(a1).' R+R*sin(a1).'; R*cos(a2).' -R+R*sin(a2).'];
end

% ----- 기구학 -----
function [TEC,TES] = camMount(c)                      % TCP 좌표계 E 기준 카메라 C와 센서 S의 자세
R = [0 0 1; -1 0 0; 0 -1 0];                          % 열 = x_C(오른쪽), y_C(아래), z_C(광축 = +x_E)
TEC = [R c.camOffset(:); 0 0 0 1];
TES = [R*diag([-1 -1 1]) c.camOffset(:); 0 0 0 1];
end

function [TBE,TBC] = fk(q,c)
phi = q(2)+q(3)+q(4);                                 % 툴 기울기 (0 = 수평)
r = c.L1*cos(q(2)) + c.L2*cos(q(2)+q(3)) + c.L3*cos(phi);
z = c.h0 + c.L1*sin(q(2)) + c.L2*sin(q(2)+q(3)) + c.L3*sin(phi);
Rb = rotz(q(1))*roty(-phi)*rotz(q(5));                % 몸통 회전 -> 툴 숙이기 -> 툴 회전
TBE = [Rb [r*cos(q(1)); r*sin(q(1)); z]; 0 0 0 1];
if nargout > 1, TBC = TBE*camMount(c); end
end
function R = rotz(a), R = [cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1]; end
function R = roty(a), R = [cos(a) 0 sin(a); 0 1 0; -sin(a) 0 cos(a)]; end

function q = ikq(p,phi,q5,c)                          % TCP 위치 p, 툴 기울기 phi, 툴 회전 q5
th1 = atan2(p(2),p(1));
R = hypot(p(1),p(2)) - c.L3*cos(phi); dz = p(3) - c.h0 - c.L3*sin(phi);   % 팔 평면 안의 J4 관절점
D = (R^2 + dz^2 - c.L1^2 - c.L2^2)/(2*c.L1*c.L2);     % = cos(th3)
if abs(D) > 1, error('Unreachable TCP [%.3f %.3f %.3f] m',p); end
th3 = -acos(D);                                       % elbow up
th2 = atan2(dz,R) - atan2(c.L2*sin(th3), c.L1 + c.L2*cos(th3));
q = [th1, th2, th3, phi-(th2+th3), q5];
end

function S = state(tcp,yaw)                           % 툴 수평(phi = 0)에서 원하는 yaw를 갖는 상태
S = [tcp 0 wrapPi(yaw - atan2(tcp(2),tcp(1)))];
end

function tcp = tcpOfTip(tip,yaw,c)                    % 펜 끝 목표 -> TCP 목표 (툴 수평)
off = rotz(yaw)*[c.penOffset; 0; -c.penLen];
tcp = tip - off.';
end

function s = cubicS(t)                                % 시작/끝 속도 0인 3차 다항식 (T = 1로 정규화)
s = 3*t^2 - 2*t^3;
end

% ----- 비전 -----
function P = backproject(Z,TBC,c)                     % 픽셀 + depth -> 카메라 좌표 -> base 좌표
[H,W] = size(Z); [U,V] = meshgrid((1:W)-0.5,(1:H)-0.5); f = c.K(1,1);
Pc = [(U(:)-c.K(1,3)).*Z(:)/f, (V(:)-c.K(2,3)).*Z(:)/f, Z(:), ones(numel(Z),1)];
Pb = (TBC*Pc.').'; P = Pb(:,1:3);
end

function [ctr,th,side] = squareFit(xy)                % 최소 면적 사각형으로 윗면의 중심, 회전각, 한 변
c0 = mean(xy,1); best = inf;
for t = deg2rad(0:0.25:89.75)
    L = (xy-c0)*[cos(t) -sin(t); sin(t) cos(t)];      % 회전된 축에 투영
    rg = max(L) - min(L); A = rg(1)*rg(2);
    if A < best, best = A; th = t; mid = (max(L)+min(L))/2; sd = rg; end
end
ctr = c0 + mid*[cos(th) sin(th); -sin(th) cos(th)];
side = mean(sd);
end

function [tilt,Zc] = planeCheck(Z,c)                  % 영상 중앙 depth로 평면을 맞춰 기울기를 잰다
[H,W] = size(Z); rr = round(H/2) + (-30:30); cc = round(W/2) + (-30:30);
[Cc,Rr] = meshgrid(cc,rr); z = Z(sub2ind([H W],Rr(:),Cc(:))); f = c.K(1,1);
Pc = [((Cc(:)-0.5)-c.K(1,3)).*z/f, ((Rr(:)-0.5)-c.K(2,3)).*z/f, z];
[~,~,Vs] = svd(Pc - mean(Pc,1),0); nrm = Vs(:,3);
tilt = acosd(min(1,abs(nrm(3)))); Zc = median(z);
end

function E = cannyEdges(I)                            % Image Processing Toolbox가 있으면 edge 사용
if exist('edge','file') == 2
    E = edge(I/255,'canny');
else
    E = cannyLite(I);
end
end
function E = cannyLite(I)                             % 기본 MATLAB만으로 만든 Canny
[x,y] = meshgrid(-2:2); G = exp(-(x.^2+y.^2)/2); G = G/sum(G(:));
Is = conv2(I,G,'same');
gx = filter2([-1 0 1; -2 0 2; -1 0 1],Is); gy = filter2([-1 -2 -1; 0 0 0; 1 2 1],Is);
mag = hypot(gx,gy); d = mod(round(atan2(gy,gx)/(pi/4)),4);
offs = [0 1; 1 1; 1 0; 1 -1];                         % 기울기 방향의 이웃 (행, 열)
nms = mag;
for k = 0:3
    o = offs(k+1,:);
    m1 = circshift(mag,-o); m2 = circshift(mag,o);
    nms(d==k & (mag < m1 | mag < m2)) = 0;
end
hi = 0.2*max(nms(:)); lo = 0.08*max(nms(:));
E = nms >= hi; weak = nms >= lo;
while true                                            % hysteresis: 강한 edge와 이어진 약한 edge만
    En = weak & conv2(double(E),ones(3),'same') > 0;
    if isequal(En,E), break; end
    E = En;
end
end

function a = gray(img)
a = double(img);
if size(a,3) == 3, a = 0.2989*a(:,:,1) + 0.5870*a(:,:,2) + 0.1140*a(:,:,3); end
end

% ----- 경로 -----
function ord = orderPoints(P,r,col,sz)                % 이웃 픽셀을 따라 획을 추적하고, 획끼리는 가까운 끝점으로 잇는다
N = numel(r); map = zeros(sz); map(sub2ind(sz,r,col)) = 1:N;   % 픽셀 -> 점 번호
nb = [0 1; 1 0; 0 -1; -1 0; 1 1; 1 -1; -1 1; -1 -1];  % 4-이웃을 대각선보다 먼저 본다
used = false(N,1); strokes = {};
while ~all(used)
    todo = find(~used); deg = arrayfun(@(k) numel(freeNb(k,r,col,map,used,nb,sz)),todo);
    [~,i] = min(deg); cur = todo(i);                   % 남은 이웃이 가장 적은 점(끝점)에서 출발
    st = cur; used(cur) = true;
    while true
        f = freeNb(cur,r,col,map,used,nb,sz);
        if isempty(f), break; end
        cur = f(1); used(cur) = true; st(end+1,1) = cur; %#ok<AGROW>
    end
    strokes{end+1} = st; %#ok<AGROW>   % 짧은 조각도 모두 남긴다 (끊긴 edge를 끝점 연결로 이어 붙이기 위해)
end
[~,ix] = sort(cellfun(@numel,strokes),'descend'); strokes = strokes(ix);
keepS = true(1,numel(strokes)); Kp = zeros(0,2);       % 긴 획 옆에 붙은 평행 중복 조각은 버린다
for k = 1:numel(strokes)
    pk = [r(strokes{k}) col(strokes{k})];
    if ~isempty(Kp)
        dmin = arrayfun(@(j) min(sum((Kp - pk(j,:)).^2,2)),1:size(pk,1));
        if mean(dmin <= 2.25) > 0.8, keepS(k) = false; continue; end   % 80% 이상이 1.5 px 안이면 중복
    end
    Kp = [Kp; pk]; %#ok<AGROW>
end
strokes = strokes(keepS);
ends = cell2mat(cellfun(@(s) [s(1); s(end)],strokes,'UniformOutput',false));
owner = repelem(1:numel(strokes),2).';
iso = zeros(numel(ends),1);                            % 끝점마다 다른 획 끝점까지의 최소 거리
for e = 1:numel(ends)
    o = owner ~= owner(e);
    if any(o), iso(e) = min(sqrt(sum((P(ends(o),:) - P(ends(e),:)).^2,2))); else, iso(e) = inf; end
end
[~,e0] = max(iso); k0 = owner(e0);                     % 가장 고립된 끝점 = 그림의 진짜 끝에서 출발
s = strokes{k0}; if s(end) == ends(e0), s = flipud(s); end
ord = s; left = true(1,numel(strokes)); left(k0) = false;
while any(left)
    p = P(ord(end),:); best = inf;
    for k = find(left)
        d1 = norm(P(strokes{k}(1),:)-p); d2 = norm(P(strokes{k}(end),:)-p);
        if d1 < best, best = d1; bk = k; rv = false; end
        if d2 < best, best = d2; bk = k; rv = true; end
    end
    s = strokes{bk}; if rv, s = flipud(s); end
    ord = [ord; s]; left(bk) = false; %#ok<AGROW>
end
end
function f = freeNb(k,r,col,map,used,nb,sz)           % 아직 안 간 8-이웃 점 번호
f = [];
for j = 1:8
    rr = r(k)+nb(j,1); cc = col(k)+nb(j,2);
    if rr<1 || cc<1 || rr>sz(1) || cc>sz(2), continue; end
    m = map(rr,cc);
    if m && ~used(m), f(end+1) = m; end %#ok<AGROW>
end
end

function W = resampleArc(path,ds)                     % 호 길이 기준으로 일정 간격 waypoint
s = [0; cumsum(sqrt(sum(diff(path).^2,2)))];
[s,iu] = unique(s); path = path(iu,:);
t = (0:ds:s(end)).';
if t(end) < s(end), t(end+1) = s(end); end
W = interp1(s,path,t);
end

function Cv = catmullRom(W,nSub)                      % 모든 waypoint를 지나는 C1 연속 곡선
n = size(W,1); Pm = [W(1,:); W; W(end,:)];            % 끝점 복제
m = (Pm(3:end,:) - Pm(1:end-2,:))/2;                  % m_i = (p_{i+1} - p_{i-1}) / 2
Cv = zeros((n-1)*nSub+1,2); k = 0;
for i = 1:n-1
    for j = 0:nSub-1
        u = j/nSub; u2 = u^2; u3 = u^3; k = k+1;
        Cv(k,:) = (2*u3-3*u2+1)*W(i,:) + (u3-2*u2+u)*m(i,:) + (-2*u3+3*u2)*W(i+1,:) + (u3-u2)*m(i+1,:);
    end
end
Cv(end,:) = W(end,:);
end

function [rmsE,maxE,covE] = drawError(trail,ideal)    % 그린 점 -> 원래 모양 거리(RMS, 최대), 원래 모양 -> 그린 점 최대 거리(빠진 부분)
if isempty(trail), rmsE = NaN; maxE = NaN; covE = NaN; return; end
d = zeros(size(trail,1),1);
for k = 1:size(trail,1), d(k) = sqrt(min(sum((ideal - trail(k,1:2)).^2,2))); end
rmsE = sqrt(mean(d.^2)); maxE = max(d);
g = zeros(size(ideal,1),1);
for k = 1:size(ideal,1), g(k) = sqrt(min(sum((trail(:,1:2) - ideal(k,:)).^2,2))); end
covE = max(g);                                        % 크면 원래 모양의 일부를 안 그린 것
end

% ----- 장면 생성 -----
function h = buildScene(sim,c)
for nm = {'/PRJ_Robot','/PRJ_Env'}                    % 현재 설정값으로 매번 새로 만든다
    o = sim.getObject(nm{1},struct('noError',true));
    if o >= 0, sim.removeObjects(vec(sim.getObjectsInTree(o,sim.handle_all,0))); end
end
try, rev = sim.joint_revolute; catch, rev = sim.joint_revolute_subtype; end
box = sim.primitiveshape_cuboid; cyl = sim.primitiveshape_cylinder;
grey = [0.55 0.58 0.62]; blue = [0.15 0.35 0.65]; dark = [0.15 0.16 0.17];
% --- 로봇 (HW3와 같은 구조) ---
h.robot = sim.createDummy(0.01); sim.setObjectAlias(h.robot,'PRJ_Robot'); h.base = h.robot;
shape(sim,'Column',h.robot,cyl,[0.08 0.08 c.h0],[0 0 c.h0/2],[0 0 0],grey);
h.j(1) = joint(sim,rev,'J1',h.robot,[0 0 c.h0],[0 0 0]);
h.j(2) = joint(sim,rev,'J2',h.j(1),[0 0 0],[pi/2 0 0]);
shape(sim,'Link1',h.j(2),box,[c.L1 0.030 0.025],[c.L1/2 0 0],[0 0 0],blue);
h.j(3) = joint(sim,rev,'J3',h.j(2),[c.L1 0 0],[0 0 0]);
shape(sim,'Link2',h.j(3),box,[c.L2 0.026 0.022],[c.L2/2 0 0],[0 0 0],blue);
h.j(4) = joint(sim,rev,'J4',h.j(3),[c.L2 0 0],[0 0 0]);
shape(sim,'Link3',h.j(4),box,[c.L3 0.020 0.020],[c.L3/2 0 0],[0 0 0],grey);
h.j(5) = joint(sim,rev,'J5',h.j(4),[c.L3 0 0],[-pi/2 0 0]);
h.tcp = sim.createDummy(0.006); sim.setObjectAlias(h.tcp,'TCP'); place(sim,h.tcp,h.j(5),[0 0 0],[0 0 0]);
% --- 툴: 펜(뒤, 아래 방향) + 카메라(앞, 앞 방향) ---
x0 = c.penOffset - 0.008; x1 = c.camOffset(1);
shape(sim,'ToolBar',h.tcp,box,[x1-x0 0.012 0.012],[(x0+x1)/2 0 0],[0 0 0],dark);
shape(sim,'Pen',h.tcp,cyl,[0.006 0.006 c.penLen],[c.penOffset 0 -c.penLen/2],[0 0 0],[0.60 0.21 0.34]);
h.penTip = sim.createDummy(0.004); sim.setObjectAlias(h.penTip,'PenTip');
place(sim,h.penTip,h.tcp,[c.penOffset 0 -c.penLen],[0 0 0]);
[TEC,TES] = camMount(c);
h.cam = sim.createVisionSensor(7,[c.W c.H 0 0],[c.near c.far c.fov 0.01 0 0 0.2 0.2 0.2 0 0]);
sim.setObjectAlias(h.cam,'Camera'); sim.setObjectParent(h.cam,h.tcp,true);
sim.setObjectMatrix(h.cam,reshape(TES(1:3,:).',1,12),h.tcp);
shape(sim,'CameraHousing',h.tcp,box,[0.018 0.018 0.018],(TEC(1:3,4)-0.011*TEC(1:3,3)).',[0 0 0],[0.33 0.29 0.72]);
% --- 환경 ---
env = sim.createDummy(0.003); sim.setObjectAlias(env,'PRJ_Env');
shape(sim,'WorkPlate',env,box,[0.60 0.70 c.plateThick],[0.20 0.10 -c.plateThick/2],[0 0 0],[0.62 0.66 0.70]);
white = [0.95 0.95 0.95]; black = [0.03 0.03 0.03];
pp = shape(sim,'Paper',env,box,[c.paperSize c.paperThick],[c.paperCenter c.paperThick/2],[0 0 0],white); flat(sim,pp,white);
s = c.cubeSide; ps = c.pedestal;
shape(sim,'Pedestal',env,box,[ps(1) ps(1) ps(2)],[c.cubeXY ps(2)/2],[0 0 c.cubeYaw],[0.45 0.45 0.45]);
h.cube = shape(sim,'Cube',env,box,[s s s],[c.cubeXY ps(2)+s/2],[0 0 c.cubeYaw],white); flat(sim,h.cube,white);
n = [cos(c.cubeYaw) sin(c.cubeYaw) 0];               % 그림 면(정육면체 +x면)의 법선
xF = cross([0 0 1],n); Rf = [xF(:) [0;0;1] n(:)];     % 면 좌표계: x = 오른쪽(정면에서 볼 때), y = 위, z = 법선
pF = [c.cubeXY ps(2)+s/2] + n*s/2;
h.face = sim.createDummy(0.004); sim.setObjectAlias(h.face,'FaceCentre');
sim.setObjectMatrix(h.face,reshape([Rf pF(:)].',1,12),sim.handle_world);
sim.setObjectParent(h.face,h.cube,true);
S = c.S;
for k = 1:size(S,1)-1                                 % 그림을 얇은 검은 선분으로 붙인다
    d = S(k+1,:) - S(k,:); m = (S(k+1,:) + S(k,:))/2;
    t = shape(sim,sprintf('Ink%03d',k),h.face,box,[norm(d)+c.inkW c.inkW c.inkT],[m c.inkT/2],[0 0 atan2(d(2),d(1))],black);
    flat(sim,t,black);
end
end
function o = joint(sim,kind,name,parent,p,ori)
o = sim.createJoint(kind,sim.jointmode_kinematic,0,[0.04 0.012]);
place(sim,o,parent,p,ori); sim.setObjectAlias(o,name);
sim.setJointInterval(o,true,[-pi 2*pi]); sim.setJointPosition(o,0);
end
function o = shape(sim,name,parent,kind,sz,p,ori,color)
o = sim.createPrimitiveShape(kind,sz); sim.setObjectAlias(o,name);
sim.setObjectInt32Param(o,sim.shapeintparam_static,1);
place(sim,o,parent,p,ori);
sim.setObjectColor(o,0,sim.colorcomponent_ambient_diffuse,color);
end
function place(sim,o,parent,p,ori)                    % 부모 기준 위치와 자세 설정
sim.setObjectParent(o,parent,false);
sim.setObjectPosition(o,p,parent); sim.setObjectOrientation(o,ori,parent);
end
function flat(sim,o,color)
sim.setObjectColor(o,0,sim.colorcomponent_emission,0.25*color);
sim.setObjectColor(o,0,sim.colorcomponent_specular,[0 0 0]);
end

% ----- 그림 저장 (보고서용) -----
function saveDepth(out,name,Z)
f = figure('Visible','off','Color','w'); g = onCleanup(@() close(f));
imagesc(Z); axis image; colorbar; title('Depth (m)');
exportgraphics(gca,fullfile(out,name),'Resolution',150);
end
function saveCubeDetect(out,P,cand,top,ctr,th,side,n,gt,c)
f = figure('Visible','off','Color','w'); g = onCleanup(@() close(f)); hold on; axis equal; grid on;
plot(P(cand,1),P(cand,2),'.','Color',[0.6 0.6 0.6]); plot(P(top,1),P(top,2),'.','Color',[0.11 0.62 0.46]);
Rm = [cos(th) -sin(th); sin(th) cos(th)]; sq = (Rm*([1 1 -1 -1 1; 1 -1 -1 1 1]*side/2)).' + ctr;
plot(sq(:,1),sq(:,2),'k-','LineWidth',1.5);
quiver(ctr(1),ctr(2),0.05*n(1),0.05*n(2),0,'Color',[0.85 0.35 0.19],'LineWidth',2);
plot(gt(1),gt(2),'rp','MarkerFaceColor','r'); plot(0,0,'ks','MarkerFaceColor','k');
xlabel('x (m)'); ylabel('y (m)'); title('Cube detection from the overview depth');
legend({'Raised pixels','Top face','Estimated square','Face normal n','Truth','Base'},'Location','best');
exportgraphics(gca,fullfile(out,'p1_cube_detect.png'),'Resolution',150);
end
function saveEdges(out,E,keep)
f = figure('Visible','off','Color','w'); g = onCleanup(@() close(f));
imshowSimple(uint8(255*~E)); title('Canny edges (two per line)');
exportgraphics(gca,fullfile(out,'p3_canny.png'),'Resolution',150);
clf(f); imshowSimple(uint8(255*~keep)); title('Kept edges: one side (G_x > 0 or G_y > 0)');
exportgraphics(gca,fullfile(out,'p3_kept.png'),'Resolution',150);
end
function imshowSimple(im)
if size(im,3) == 1, im = repmat(im,1,1,3); end
image(im); axis image off;
end
function savePlan(out,path,wpFace,wp,curve,c)
f = figure('Visible','off','Color','w'); g = onCleanup(@() close(f));
subplot(1,2,1); hold on; axis equal; grid on;
plot(1000*path(:,1),1000*path(:,2),'-','Color',[0.7 0.7 0.7]);
plot(1000*wpFace(:,1),1000*wpFace(:,2),'ko','MarkerSize',3);
plot(1000*wpFace(1,1),1000*wpFace(1,2),'go','MarkerFaceColor','g');
xlabel('a (mm)'); ylabel('b (mm)'); title('Ordered points on the face');
subplot(1,2,2); hold on; axis equal; grid on;
pc = c.paperCenter; ps = c.paperSize/2;
plot(pc(1)+[-1 1 1 -1 -1]*ps(1),pc(2)+[-1 -1 1 1 -1]*ps(2),'k-');
plot(wp(:,1),wp(:,2),'ko','MarkerSize',3); plot(curve(:,1),curve(:,2),'-','Color',[0.85 0.35 0.19],'LineWidth',1.4);
xlabel('x (m)'); ylabel('y (m)'); title('Waypoints and Catmull-Rom curve on paper');
exportgraphics(f,fullfile(out,'p4_plan.png'),'Resolution',150);
end
function saveDrawing(out,trail,ideal,curve,c)
f = figure('Visible','off','Color','w'); g = onCleanup(@() close(f)); hold on; axis equal; grid on;
pc = c.paperCenter; ps = c.paperSize/2;
plot(pc(1)+[-1 1 1 -1 -1]*ps(1),pc(2)+[-1 -1 1 1 -1]*ps(2),'k-');
plot(ideal(:,1),ideal(:,2),'-','Color',[0.7 0.7 0.7],'LineWidth',3);
plot(curve(:,1),curve(:,2),'--','Color',[0.85 0.35 0.19]);
if ~isempty(trail), plot(trail(:,1),trail(:,2),'-','Color',[0.10 0.25 0.80],'LineWidth',1.4); end
xlabel('x (m)'); ylabel('y (m)'); legend({'Paper','Ideal shape','Planned curve','Pen trace'},'Location','best');
title('Drawing result');
exportgraphics(gca,fullfile(out,'p5_drawing.png'),'Resolution',150);
end

% ----- 보조 함수 -----
function addCoppeliaPath()
if exist('RemoteAPIClient','class') == 8 || exist('RemoteAPIClient','file') == 2, return; end
bases = {'C:\Program Files\CoppeliaRobotics','C:\Program Files (x86)\CoppeliaRobotics', ...
         fullfile(getenv('USERPROFILE'),'AppData','Local','Programs','CoppeliaRobotics')};
for i = 1:numel(bases)
    if ~isfolder(bases{i}), continue; end
    hit = dir(fullfile(bases{i},'**','clients','matlab','RemoteAPIClient.m'));
    if ~isempty(hit)
        addpath(hit(1).folder); fprintf('CoppeliaSim MATLAB client: %s\n',hit(1).folder); return;
    end
end
error('RemoteAPIClient.m not found. Find it in Windows Explorer and run addpath(''that folder'') once.');
end
function T = getT(sim,obj,rel)
raw = vec(sim.getObjectMatrix(obj,rel)); T = [reshape(raw,4,3).'; 0 0 0 1];
end
function a = vec(v)
if iscell(v), v = cell2mat(v); end
a = double(v(:)).';
end
function a = wrapPi(a)
a = mod(a+pi,2*pi) - pi;
end
function stopRun(sim)
try, if sim.getSimulationState()~=sim.simulation_stopped, sim.stopSimulation(true); end, catch, end
try, sim.setStepping(false); catch, end
end

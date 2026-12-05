function tests = testIapwsSat
%TESTIAPWSSAT  Validate iapwsSat against IAPWS-95 reference saturation data.
tests = functiontests(localfunctions);
end

function testReferenceTable(tc)
% Columns: P [MPa], Tsat [degC], rho_f, rho_g [kg/m^3], h_f, h_g [kJ/kg]
% (IAPWS-95 based standard steam-table values).
ref = [ 0.1   99.61  958.6   0.5903  417.5  2675.0
        0.5  151.83  915.3   2.668   640.2  2748.1
        1.0  179.88  887.1   5.145   762.7  2777.1
        2.0  212.38  849.8  10.04    908.6  2798.4
        5.0  263.94  777.4  25.35   1154.5  2794.2
        7.0  285.83  739.7  36.53   1267.4  2772.6
       10.0  311.00  688.4  55.46   1407.9  2725.5
       15.0  342.16  603.5  96.71   1610.2  2610.9
       18.0  356.99  543.0 134.1    1732.2  2510.5
       20.0  365.75  490.2 170.6    1827.2  2412.3 ];
s = iapwsSat(ref(:,1) * 1e6);
tc.verifyEqual(s.TsatC,   ref(:,2), "AbsTol", 0.15);
tc.verifyEqual(s.rho_f,   ref(:,3), "RelTol", 6e-3);
tc.verifyEqual(s.rho_g,   ref(:,4), "RelTol", 1e-2);
tc.verifyEqual(s.h_f/1e3, ref(:,5), "RelTol", 4e-3);
tc.verifyEqual(s.h_g/1e3, ref(:,6), "RelTol", 4e-3);
end

function testSurfaceTensionAndClapeyron(tc)
s = iapwsSat([0.1e6, 7e6, 15e6]);
tc.verifyEqual(s.sigma(1), 0.0589, "AbsTol", 5e-4);   % ~100 degC
tc.verifyEqual(s.sigma(2), 0.0176, "AbsTol", 6e-4);   % ~285.8 degC
tc.verifyGreaterThan(s.h_fg, 0);
tc.verifyGreaterThan(s.rho_f, s.rho_g);
tc.verifyGreaterThan(s.dpdT, 0);
% Clapeyron identity h_fg = T (1/rho_g - 1/rho_f) dp/dT holds exactly by construction.
hfgClap = s.Tsat .* (1./s.rho_g - 1./s.rho_f) .* s.dpdT;
tc.verifyEqual(s.h_fg, hfgClap, "RelTol", 1e-9);
end

function testShapeAndRange(tc)
P = [1e6; 5e6; 10e6];
s = iapwsSat(P);
tc.verifySize(s.h_fg, size(P));
tc.verifyError(@() iapwsSat(100),  "iapwsSat:range");
tc.verifyError(@() iapwsSat(25e6), "iapwsSat:range");
end

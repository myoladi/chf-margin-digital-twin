function groups = chfDimensionlessGroups(state, props)
%CHFDIMENSIONLESSGROUPS  Thermal-hydraulic dimensionless groups for CHF features.
%   GROUPS = CHFDIMENSIONLESSGROUPS(STATE, PROPS) returns a struct of
%   dimensionless groups used as physics-informed features for CHF/DNB
%   modelling. Inputs are passed as structs so the function stays a pure,
%   testable mapping that does not depend on any steam-property toolbox.
%
%   STATE fields (scalar or equal-size arrays):
%       G    - mass flux                        [kg/(m^2 s)]
%       Dh   - hydraulic diameter               [m]
%       qpp  - wall heat flux                   [W/m^2]
%       Tin  - liquid inlet temperature         [degC]
%
%   PROPS fields (saturated properties at system pressure; scalar or
%   broadcast-compatible with STATE):
%       rho_l - saturated liquid density        [kg/m^3]
%       rho_g - saturated vapour density        [kg/m^3]
%       h_fg  - latent heat of vaporisation     [J/kg]
%       sigma - surface tension                 [N/m]
%       mu_l  - saturated liquid viscosity      [Pa s]
%       cp_l  - saturated liquid specific heat  [J/(kg K)]
%       Tsat  - saturation temperature          [degC]
%
%   GROUPS fields:
%       Re       = G*Dh/mu_l            - Reynolds number
%       Bo       = qpp/(G*h_fg)         - boiling number
%       We       = G^2*Dh/(rho_l*sigma) - Weber number
%       Ja       = cp_l*(Tsat-Tin)/h_fg - Jakob (inlet subcooling) number
%       rhoRatio = rho_l/rho_g          - liquid-to-vapour density ratio
%
%   Example:
%       state = struct('G',2000,'Dh',8e-3,'qpp',1e6,'Tin',270);
%       props = struct('rho_l',740,'rho_g',36.5,'h_fg',1.505e6, ...
%                      'sigma',0.0166,'mu_l',9.12e-5,'cp_l',5400,'Tsat',285.8);
%       g = chfDimensionlessGroups(state, props);

arguments
    state (1,1) struct
    props (1,1) struct
end

requiredState = ["G", "Dh", "qpp", "Tin"];
requiredProps = ["rho_l", "rho_g", "h_fg", "sigma", "mu_l", "cp_l", "Tsat"];
mustHaveFields(state, requiredState, "state");
mustHaveFields(props, requiredProps, "props");

groups.Re       = state.G .* state.Dh ./ props.mu_l;
groups.Bo       = state.qpp ./ (state.G .* props.h_fg);
groups.We       = state.G.^2 .* state.Dh ./ (props.rho_l .* props.sigma);
groups.Ja       = props.cp_l .* (props.Tsat - state.Tin) ./ props.h_fg;
groups.rhoRatio = props.rho_l ./ props.rho_g;
end

function mustHaveFields(s, requiredFields, name)
%MUSTHAVEFIELDS  Error if struct S is missing any of REQUIREDFIELDS.
missingFields = requiredFields(~isfield(s, requiredFields));
if ~isempty(missingFields)
    error("chfDimensionlessGroups:missingField", ...
        "%s is missing required field(s): %s", name, strjoin(missingFields, ", "));
end
end

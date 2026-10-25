/** Small shared accessibility layer; no visible toolbar additions. */
export const accessibilityCSS=`@media(prefers-reduced-motion:reduce){*,*::before,*::after{animation-duration:.001ms!important;transition-duration:.001ms!important;scroll-behavior:auto!important}}button:disabled{cursor:default;opacity:.5}summary:focus-visible,select:focus-visible{outline:3px solid #3067c9;outline-offset:2px}`;
export function accessibleStatus(status:HTMLElement){status.setAttribute('role','status');status.setAttribute('aria-live','polite');status.setAttribute('aria-atomic','true');}

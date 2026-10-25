import {defineConfig} from '@playwright/test';
export default defineConfig({testDir:'tests',testMatch:['browser.spec.ts','interaction.spec.ts','three.spec.ts','advanced3d.spec.ts','complex.spec.ts','algebra.spec.ts','release.spec.ts'],workers:1,use:{browserName:'chromium',headless:true,viewport:{width:1100,height:900}},reporter:'list'});

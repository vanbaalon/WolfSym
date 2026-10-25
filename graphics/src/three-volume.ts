/** Three.js's bundled ray marcher. No user shaders or executable scene content. */
import * as T from 'three';
import { VolumeRenderShader1 } from 'three/examples/jsm/shaders/VolumeShader.js';
import { fieldColor3, type Volume3 } from './three-fields';
import type { Bounds3, Vec3 } from './three-model';
import type { Plane3, FieldControl3 } from './three-fields-model';
export function volumeObjects3(volumes: Volume3[], norm: {
    scale: number;
    to: (p: Vec3) => T.Vector3;
}, bounds: Bounds3, planes: Plane3[], controls: Record<string, FieldControl3>) {
    const objects: T.Mesh[] = [], textures: T.Texture[] = [];
    for (const volume of volumes) {
        const { grid } = volume, size = grid.size, finite = grid.values.filter((v): v is number => v !== null), minimum = finite.reduce((a, b) => Math.min(a, b), Infinity), maximum = finite.reduce((a, b) => Math.max(a, b), -Infinity);
        if (!Number.isFinite(minimum))
            continue;
        const span = maximum > minimum ? maximum - minimum : 1, bytes = new Uint8Array(grid.values.length * 2);
        grid.values.forEach((v, i) => { bytes[2 * i] = v === null ? 0 : Math.round((v - minimum) / span * 255); bytes[2 * i + 1] = v === null ? 0 : 255; });
        const texture = new T.Data3DTexture(bytes, ...size);
        texture.format = T.RGFormat;
        texture.type = T.UnsignedByteType;
        texture.minFilter = T.LinearFilter;
        texture.magFilter = T.LinearFilter;
        texture.unpackAlignment = 1;
        texture.needsUpdate = true;
        textures.push(texture);
        const control = controls[volume.id] ?? {}, effectiveMode = control.mode ?? volume.mode;
        grid.values.forEach((v, i) => { if (v === null)
            return; const z = Math.floor(i / (size[0] * size[1])), y = Math.floor(i / size[0]) % size[1], x = i % size[0]; for (const [a, b, c] of [[x - 1, y, z], [x + 1, y, z], [x, y - 1, z], [x, y + 1, z], [x, y, z - 1], [x, y, z + 1]]) {
            if (a < 0 || b < 0 || c < 0 || a >= size[0] || b >= size[1] || c >= size[2])
                continue;
            const j = a + size[0] * (b + size[1] * c);
            if (grid.signatures[j] !== grid.signatures[i] || grid.guards[j].some((v, k) => v * grid.guards[i][k] < 0))
                bytes[2 * i + 1] = 0;
        } });
        const rgba = new Uint8Array(256 * 4);
        for (let i = 0; i < 256; i++) {
            const color = new T.Color(fieldColor3(volume.scale.domain[0] + (volume.scale.domain[1] - volume.scale.domain[0]) * i / 255, volume.scale)).getHex();
            rgba.set([(color >> 16) & 255, (color >> 8) & 255, color & 255, Math.round(volume.opacity * (effectiveMode === 'mip' ? i / 255 : 1) * 255)], i * 4);
        }
        const transfer = new T.DataTexture(rgba, 256, 1, T.RGBAFormat);
        transfer.minFilter = T.LinearFilter;
        transfer.magFilter = T.LinearFilter;
        transfer.colorSpace = T.SRGBColorSpace;
        transfer.needsUpdate = true;
        textures.push(transfer);
        const uniforms: Record<string, T.IUniform> = T.UniformsUtils.clone(VolumeRenderShader1.uniforms);
        uniforms.u_data.value = texture;
        uniforms.u_cmdata.value = transfer;
        uniforms.u_size.value = new T.Vector3(...size);
        uniforms.u_clim.value = new T.Vector2(...volume.scale.domain.map(v => (v - minimum) / span) as [
            number,
            number
        ]);
        uniforms.u_renderstyle.value = (control.mode ?? volume.mode) === 'mip' ? 0 : 1;
        uniforms.u_renderthreshold.value = ((control.level ?? volume.level) - minimum) / span;
        const all: Plane3[] = [...planes.filter(p => p.enabled && p.clip)];
        for (let axis = 0; axis < 3; axis++)
            for (const side of [1, -1])
                all.push({ normal: [0, 0, 0].map((_, a) => a === axis ? side : 0) as Vec3, offset: side * bounds[axis][side === 1 ? 0 : 1], enabled: true, clip: true, section: false, color: '#000000' });
        const clip = Array.from({ length: 10 }, () => new T.Vector4(0, 0, 0, 1));
        all.forEach((p, i) => clip[i].set(...p.normal.map((v, a) => v * (grid.ranges[a][1] - grid.ranges[a][0]) * size[a] / (size[a] - 1)) as Vec3, p.normal.reduce((s, v, a) => s + v * grid.ranges[a][0], 0) - p.offset));
        uniforms.u_clip = { value: clip };
        let fragment = VolumeRenderShader1.fragmentShader.replace('uniform vec3 u_size;', 'uniform vec3 u_size;\n uniform vec4 u_clip[10];');
        fragment = fragment.replace('return texture(u_data, texcoords.xyz).r;', `for(int i=0;i<10;i++)if(dot(u_clip[i],vec4(texcoords,1.0)) < 0.0)return -1e6;vec2 sampleValue=texture(u_data, texcoords.xyz+vec3(0.5)/u_size).rg;if(sampleValue.g<0.999)return -1e6;return sampleValue.r;`);
        fragment = fragment.replace('val = (val - u_clim[0])', 'if(val < -1000.0)return vec4(0.0);\n val = (val - u_clim[0])');
        fragment = fragment.replace(/if\s*\(gl_FragColor.a < 0.05\)\s*discard;/, '$&\n #include <colorspace_fragment>');
        const material = new T.ShaderMaterial({ uniforms, vertexShader: VolumeRenderShader1.vertexShader, fragmentShader: fragment, side: T.BackSide, transparent: true, depthWrite: false });
        const geometry = new T.BoxGeometry(...size).translate(...size.map(v => v / 2 - .5) as Vec3), mesh = new T.Mesh(geometry, material);
        mesh.position.copy(norm.to(grid.ranges.map(r => r[0]) as Vec3));
        mesh.scale.set(...grid.ranges.map((r, a) => (r[1] - r[0]) / (size[a] - 1) / norm.scale) as Vec3);
        mesh.visible = false;
        mesh.userData = { volume: volume.id };
        mesh.renderOrder = 2;
        objects.push(mesh);
    }
    return { objects, textures };
}

#ifndef VIRIDIS_H
#define VIRIDIS_H

typedef struct { float r, g, b; } Color;
static Color viridis_colormap[256];

static void init_viridis_colormap(void) {
    for (int i = 0; i < 256; i++) {
        float t = i / 255.0f;
        if (t < 0.25f) {
            float x = t * 4.0f;
            viridis_colormap[i].r = 0.267f + (0.118f - 0.267f) * x;
            viridis_colormap[i].g = 0.005f + (0.384f - 0.005f) * x;
            viridis_colormap[i].b = 0.329f + (0.468f - 0.329f) * x;
        } else if (t < 0.5f) {
            float x = (t - 0.25f) * 4.0f;
            viridis_colormap[i].r = 0.118f + (0.194f - 0.118f) * x;
            viridis_colormap[i].g = 0.384f + (0.718f - 0.384f) * x;
            viridis_colormap[i].b = 0.468f + (0.482f - 0.468f) * x;
        } else if (t < 0.75f) {
            float x = (t - 0.5f) * 4.0f;
            viridis_colormap[i].r = 0.194f + (0.478f - 0.194f) * x;
            viridis_colormap[i].g = 0.718f + (0.878f - 0.718f) * x;
            viridis_colormap[i].b = 0.482f + (0.314f - 0.482f) * x;
        } else {
            float x = (t - 0.75f) * 4.0f;
            viridis_colormap[i].r = 0.478f + (0.993f - 0.478f) * x;
            viridis_colormap[i].g = 0.878f + (0.988f - 0.878f) * x;
            viridis_colormap[i].b = 0.314f + (0.090f - 0.314f) * x;
        }
    }
}

#endif
#pragma once
#include "glm/glm.hpp"
#include <cstddef>
#include <vector>
#include <cmath>
#include <algorithm>
#include <cstdint>

namespace xpbd
{

struct AABB
{
    float l, r, b, t;
    uint32_t layer, mask;

    inline bool intersects(const AABB &other) const noexcept
    {
        return !(r < other.l || l > other.r || t < other.b || b > other.t);
    }
    inline bool layer_mask_collide(const AABB &other) const noexcept
    {
        return (mask & other.layer) || (other.mask & layer);
    }
    bool collide(const AABB &other) const noexcept
    {
        return layer_mask_collide(other) && intersects(other);
    }

    AABB get_intersection(const AABB &o) const noexcept
    {
        return {
            std::max(l, o.l),
            std::min(r, o.r),
            std::max(b, o.b),
            std::min(t, o.t),
            0, 0};
    }

    bool contains_point(const glm::vec2 &point) const noexcept
    {
        return point.x >= l && point.x <= r && point.y >= b && point.y <= t;
    }
};

class SpatialHashAABB
{
public:
    float inv_cell_size;
    size_t table_mask;

    struct Bucket
    {
        uint32_t gen = 0;
        std::vector<size_t> ids;
    };

    std::vector<Bucket> buckets;

    mutable std::vector<uint32_t> query_stamp;
    mutable uint32_t current_query = 0;
    uint32_t current_gen = 1;

    // tableSize ОБЯЗАТЕЛЬНО степень двойки, например: 1024, 2048, 4096
    explicit SpatialHashAABB(std::vector<AABB> &polygon_colliders_aabbs, float cell_size = 4.0f, size_t table_size = 2048, size_t bucket_reserve = 32, size_t max_objects_reserve = 512)
        : inv_cell_size(1.0f / cell_size), table_mask(table_size - 1)
    {
        buckets.resize(table_size);
        for (auto &b : buckets)
        {
            b.ids.reserve(bucket_reserve);
        }
        polygon_colliders_aabbs.reserve(max_objects_reserve);
        query_stamp.reserve(max_objects_reserve);
    }

    void clear() noexcept
    {
        ++current_gen;
        if (current_gen == 0)
        {
            for (auto &b : buckets)
                b.gen = 0;
            current_gen = 1;
        }
    }

    void prepare(size_t max_aabbs)
    {
        if (query_stamp.size() < max_aabbs)
            query_stamp.resize(max_aabbs, 0);
    }

    void register_aabbs(const std::vector<AABB> &polygon_colliders_aabbs)
    {
        int startX, endX, startY, endY;

        for (size_t i = 0; i < polygon_colliders_aabbs.size(); i++)
        {
            get_cell_range(polygon_colliders_aabbs[i], startX, endX, startY, endY);

            for (int cy = startY; cy <= endY; ++cy)
            {
                for (int cx = startX; cx <= endX; ++cx)
                {
                    Bucket &bucket = buckets[hash_coords(cx, cy)];
                    if (bucket.gen != current_gen)
                    {
                        bucket.gen = current_gen;
                        bucket.ids.clear();
                    }
                    bucket.ids.push_back(i);
                }
            }
        }
    }

    void get_overlapping_aabb_indices(
        std::vector<size_t> &out,
        const std::vector<AABB> &polygon_colliders_aabbs,
        const AABB &aabb,
        const std::vector<uint32_t> &culled_indices) const
    {
        out.clear();
        next_query_stamp();

        for (size_t culled_idx : culled_indices)
        {
            if (culled_idx < query_stamp.size())
                query_stamp[culled_idx] = current_query;
        }

        int startX, endX, startY, endY;
        get_cell_range(aabb, startX, endX, startY, endY);

        for (int y = startY; y <= endY; ++y)
        {
            for (int x = startX; x <= endX; ++x)
            {
                const Bucket &bucket = buckets[hash_coords(x, y)];
                if (bucket.gen != current_gen)
                    continue;

                for (size_t id : bucket.ids)
                {
                    if (query_stamp[id] == current_query)
                        continue;

                    query_stamp[id] = current_query;

                    if (aabb.collide(polygon_colliders_aabbs[id]))
                        out.push_back(id);
                }
            }
        }
    }

private:
    inline size_t hash_coords(int x, int y) const noexcept
    {
        // Классический пространственный хеш Тёшнера (Teschner) для 2D
        const uint32_t h = (static_cast<uint32_t>(x) * 73856093u) ^ (static_cast<uint32_t>(y) * 19349663u);
        return static_cast<size_t>(h) & table_mask;
    }

    static inline int fast_floor(float x) noexcept
    {
        const int i = static_cast<int>(x);
        return i - (x < static_cast<float>(i));
    }

    inline void get_cell_range(const AABB &aabb,
                               int &startX, int &endX,
                               int &startY, int &endY) const noexcept
    {
        startX = fast_floor(aabb.l * inv_cell_size);
        endX = fast_floor(aabb.r * inv_cell_size);
        startY = fast_floor(aabb.b * inv_cell_size);
        endY = fast_floor(aabb.t * inv_cell_size);
    }

    inline void next_query_stamp() const noexcept
    {
        ++current_query;
        if (current_query == 0)
        {
            std::fill(query_stamp.begin(), query_stamp.end(), 0);
            current_query = 1;
        }
    }
};
} // namespace xpbd

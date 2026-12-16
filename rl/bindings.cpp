#include <pybind11/pybind11.h>
#include "vec_env.hpp"
#include "human_env.hpp"
// #include "dog_env.hpp"  <-- новая модель

namespace py = pybind11;

PYBIND11_MODULE(xpbd_env, m)
{
    m.doc() = "XPBD Reinforcement Learning Environment bindings";

    // Автоматически создаст HumanEnv и VecHumanEnv
    xbpd_rl::bind_environment<xbpd_rl::HumanEnv>(m, "HumanEnv");
    
    // Для будущих моделей просто добавляете одну строку:
    // xbpd_rl::bind_environment<xbpd_rl::DogEnv>(m, "DogEnv");
}

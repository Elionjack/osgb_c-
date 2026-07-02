cmake_minimum_required(VERSION 3.15)
project(OsgbTo3dTiles)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# 让 CMake 自动去 vcpkg 里面寻找所有需要的第三方库
find_package(GDAL REQUIRED)
find_package(nlohmann_json REQUIRED)

# 寻找 vcpkg 自动编译出来的 OpenSceneGraph 核心组件
find_package(OpenSceneGraph REQUIRED COMPONENTS osg osgDB osgUtil)

# 建立可执行程序项目
add_executable(osgb_converter main.cpp )

# 包含头文件路径
target_include_directories(osgb_converter PRIVATE 
    ${GDAL_INCLUDE_DIRS}
    ${OPENSCENEGRAPH_INCLUDE_DIRS}
)

# 将所有库文件链接到你的程序中
target_link_libraries(osgb_converter PRIVATE 
    ${GDAL_LIBRARIES}
    nlohmann_json::nlohmann_json
    ${OPENSCENEGRAPH_LIBRARIES}
)